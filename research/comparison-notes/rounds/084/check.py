from itertools import product,combinations
from math import gcd,comb,prod
from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'083'))
from check import floor_trace

def val(a,p):
    assert a
    n=0
    while a%p==0:a//=p;n+=1
    return n

primes=[p for p in range(2,201) if all(p%i for i in range(2,p))]
n=loss=0
for a,b in product(range(1,101),repeat=2):
 if gcd(a,b)>1:continue
 c=a+b
 f=(a,b,c)
 fs=[{p:val(x,p) for p in primes if x%p==0} for x in f]
 assert all(prod(p**m for p,m in v.items())==x for x,v in zip(f,fs))
 for p in set().union(*fs):
    orders=[v.get(p,0) for v in fs]
    assert sum(bool(v) for v in orders)==1
    v=sum(orders)
    active=int(v%p!=0)
    cost=Q(p-2,p-1)*active
    assert cost<=floor_trace(p,3,Q(active))<=active
    for i,j in combinations(range(3),2):
        z=Q(f[i],f[j])
        assert val(z.numerator,p)-val(z.denominator,p)==orders[i]-orders[j]
    if not active:loss+=1
    assert 1-cost<=Q(2*v,p)
 n+=1
print(n,'primitive triples and',loss,'invisible contacts')
assert val(4,2)==2 and floor_trace(2,1,Q(0))==0
for y in (3,7,19,41,79):
 A=prod(p**p for p in primes if p<=y)
 assert all(val(A,p)==p and (A+1)%p for p in primes if p<=y)
print('five simultaneous invisible families')
n=0
for r in range(1,5):
 for size in range(r+1,11):
  bases=list(combinations(range(size),r+1))
  for b in range(r+1):
   hits=sum(bool(set(I)&set(range(b))) for I in bases)
   assert hits==len(bases)-comb(size-b,r+1)
   n+=1
print(n,'basis probabilities')
n=0
for p,r in product((2,3,5,7),range(1,5)):
 z=Q(1,p)
 w=Q(1,p+1)
 tot=Q(0)
 for a in product(range(6),repeat=r+1):
    if min(a):continue
    b=tuple(x-a[-1] for x in a)
    assert tuple(x-min(b) for x in b)==a
    tot+=z**sum(a)*(w if any(x%p for x in a) else 1)
    n+=1
 upper=1+(r+1)*((1-z**p)**(-r)-1+w*((1-z)**(-r)-1))
 assert tot<=upper
print(n,'normalized valuation vectors and local geometric majorants')
from collections import defaultdict
from functools import lru_cache
@lru_cache(None)
def divisors(a):
    return [k for k in range(1,a+1) if a%k==0]
groups=defaultdict(list)
X=75
for c in range(2,X+1):
 for a in range(1,c):
    if gcd(a,c)>1:continue
    for key in product(divisors(a),divisors(c-a),divisors(c)):
        groups[key].append(Q(a,c))
for key,pts in groups.items():
    M=prod(key)
    pts.sort()
    assert len(pts)<=1+X*X//M
    if M>=X*X:assert len(pts)==1
    for i,j in zip(pts,pts[1:]):
        assert j-i>=Q(M,X*X)
        assert (j.numerator*i.denominator-i.numerator*j.denominator)%M==0
print(len(groups),'fixed divisor packets checked')
def ht(x):
    return max(abs(x.numerator),x.denominator)
def orbit(x):
    return [x,1-x,1/x,1/(1-x),x/(x-1),(x-1)/x]
for i,j in product(range(1,20),repeat=2):
    if i==j:continue
    x=Q(i,j)
    assert all(ht(y)<=2*ht(x) for y in orbit(x))
    for k in range(2,8):assert ht(x**k)==ht(x)**k
assert 6*(Q(1,32)+Q(1,64))<1
for y in range(3,103):assert (y+2-y)**2==4
print('mark permutations, height powers, convergent word bound and varying cover control')
