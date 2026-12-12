"""Finite controls of simultaneous selection, with a stricter finite threshold."""
from math import prod, gcd
from functools import lru_cache
from hashlib import sha256
@lru_cache(None)
def factors(n):
    assert n>0
    f={}
    p=2
    while p*p<=n:
        while not n%p:
            n//=p
            f[p]=f.get(p,0)+1
        p=3 if p==2 else p+2
    if n>1:f[n]=1
    return f
X=8191
w=X.bit_length()
B=w*w
# U=2 makes a success nonvacuous here for both l=2 and l=3.
U=2
data=[(2,1,lambda x:x),(2,6,lambda x:x-37),(2,24,lambda x:x*x+1),
      (2,35,lambda x:x*(x-1)),(2,7,lambda x:2*x+1),
      (3,1,lambda x:x),(3,6,lambda x:x*x+3),(3,5,lambda x:x-14)]
def supports(l,n):
    if not n:return (),()
    f=factors(abs(n))
    return tuple(f),tuple(p for p in f if f[p]%l)
table=[[supports(l,F(x)) for x in range(X+1)] for l,c,F in data]
seen=[set(factors(l*c)) for l,c,F in data]
weights=[1]*len(data)
picked=[]
used=set(range(20))
accum=[1]*len(data)
miss=[0]*len(data)
def failure(i,n):
    j=1
    for p in table[i][n][1]:
        if p not in seen[i]:j*=p
    return (j*U**2)**data[i][0]<X or not data[i][2](n)
for step in range(B):
    best=None
    for n in range(X+1):
        if n in used:continue
        cost=sum(a for i,a in enumerate(weights) if failure(i,n))
        if best is None or cost<best[0]:best=(cost,n)
        if cost==0:break
    added,n=best
    before=sum(weights)
    for i,(l,c,F) in enumerate(data):
        if failure(i,n):
            weights[i]*=2
            miss[i]+=1
        else:
            j=prod(p for p in table[i][n][1] if p not in seen[i])
            assert gcd(accum[i],j)==1 and j>1
            assert all(abs(F(n))%p==0 and all(F(a)==0 or F(a)%p!=0 for a in picked)
                       for p in factors(j))
            accum[i]*=j
        seen[i].update(table[i][n][0])
    assert sum(weights)==before+added
    used.add(n)
    picked.append(n)
assert len(set(picked))==B and weights==[2**v for v in miss]
print('X, B, finite U',X,B,U,'first ten',picked[:10])
print('ordered sample digest',sha256(str(picked).encode()).hexdigest())
print('success counts',[B-j for j in miss])
print('disjoint prime product bit lengths',[a.bit_length() for a in accum])
# Powers, common content, zeros, and a previous prime at removable valuation.
for l in (2,3):
    assert all(not supports(l,n**l)[1] for n in range(100))
    assert not supports(l,0)[1]
    assert 5 in supports(l,5**l)[0] and 5 not in supports(l,5**l)[1]
    assert 5 in supports(l,5)[1]
    assert 5 not in set(supports(l,5)[1])-set(factors(5))
print('power, content, zero and previous-support controls rejected')
# Square-class dimension and discriminant support need different controls.
def rank_and_mass(seq):
    pivots={}
    primes=set()
    for v in seq:
        row=set(supports(2,v)[1])
        primes.update(row)
        while row:
            p=max(row)
            if p not in pivots:
                pivots[p]=row;break
            row=row^pivots[p]
    return len(pivots),prod(primes)
assert rank_and_mass([6,10,15])==(2,30)
assert rank_and_mass([2,3,5])==(3,30)
assert rank_and_mass([2,8,18])==(1,2)
print('dependent and independent classes with identical support distinguished')
# Exercise the nonuniform weight update explicitly when no argument satisfies all pairs.
flags=[[True,False],[False,True],[True,True]]
weights=[1,1]
sequence=[]
for step in range(8):
    penalty,n=min((sum(a for a,f in zip(weights,row) if f),n) for n,row in enumerate(flags))
    before=sum(weights)
    weights=[a*(1+f) for a,f in zip(weights,flags[n])]
    assert sum(weights)==before+penalty
    sequence.append(n)
assert sequence==[0,1]*4 and weights==[16,16]
print('conflicting failure masks',sequence,'weights',weights)
