"""Small exact tests for the change of origin and node conditioning."""
from itertools import product
from collections import Counter
from fractions import Fraction as F

# Translation by one of A+B X gives (A+B,B). Independence fails.
pairs = [(a+b,b) for a,b in product(range(4),repeat=2)]
assert len(set(pairs)) == 16
assert (0,3) not in pairs
assert 0 in dict(pairs) and 3 in dict(pairs).values()
for a,b,c,d,e,f in product(range(-1,2),repeat=6):
    if any((a,b,c,d,e,f)):
        assert sum(a+b*x+c*y+d*x*x+e*x*y+f*y*y == 0 for x,y in pairs) <= 8
offsets = [lambda x,y:x, lambda x,y:y, lambda x,y:x-y, lambda x,y:x+y-3]
points = [(x,y) for x,y in product(range(4),repeat=2) if all(p(x,y) for p in offsets)]
assert points and not all(p(0,0) for p in offsets)

def missed(counts,j):
    return 1-F(sum(min(n,counts[v+j]) for v,n in counts.items()),sum(counts.values()))

for m in range(2,10):
    theta = F(m-1,m)
    for c in (Counter([0]),Counter([1,1,2,4,4,4,7])):
        losses = [missed(c,j) for j in range(m)]
        assert min(losses[1:]) <= sum(losses)/m/theta
        assert losses == [missed(Counter({v:5*n for v,n in c.items()}),j) for j in range(m)]
        if len(c)==1:
            assert sum(losses)/m == theta
            assert min(losses[1:]) == 1
print('Verified common center, correlated box, root bound, repetitions and node conditioning.')
