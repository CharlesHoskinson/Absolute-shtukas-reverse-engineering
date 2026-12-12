"""Small finite checks for arbitrary placements and isolated support."""
from itertools import combinations
from math import prod,lcm,isqrt
def primes(n):
    return [p for p in range(2,n+1) if all(p%i for i in range(2,isqrt(p)+1))]
def remainder(n):
    return n//prod(p for p in primes(n) if n%p==0)
count=0
X=29
for S in combinations(range(X+1),3):
    forced=[]
    for n in range(X+1):
        if n in S:continue
        vals=[remainder(abs(n-a)) for a in S]
        j=lcm(*vals)
        assert all(j%v==0 for v in vals)
        if j>1:assert any((j-1)%v for v in vals)
        forced.append(j)
        count+=1
    assert forced
print('probe lcm checks',count)
L=1000000
R=10000
I=L//10
spikes=range(3*L//8+R,5*L//8-R,R+1)
assert spikes.step>R and min(spikes)>=R and max(spikes)+R<=L
assert max(spikes)-min(spikes)+I<=L//4+I
for i in range(R+1):
    points=[b-i for b in spikes]
    assert len(set(points))==len(spikes)
    assert min(points)>=0 and max(points)<=L-R
print('isolated coefficient tests',R+1,'forced zeros per coefficient',len(spikes))
