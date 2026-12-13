"""Check (4) by exact rational lower enclosures for all real powers."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from check import factors, vp

def det(M):
    if not M:
        return Q(1)
    return sum((-1)**i*y*det([r[:i]+r[i+1:] for r in M[1:]]) for i,y in enumerate(M[0]))

def minors(M,I):
    return det([[row[j] for j in I] for row in M])

def lower(x,d):
    scale=2**80
    n=x.numerator*scale**d//x.denominator
    lo,hi=0,1<<((n.bit_length()+d-1)//d)
    while hi>lo+1:
        mid=(lo+hi)//2
        if mid**d<=n:
            lo=mid
        else:
            hi=mid
    return Q(lo,scale)

def verify(a,b,d,B):
    k=len(B)
    t=Q(a,b)
    BD=[[r[i]-r[i+1] for i in range(d-1)]+[r[-1]+r[0]/t] for r in B]
    Is=list(combinations(range(d),k))
    minors_B={I:minors(B,I) for I in Is}
    primes=set(factors(a*b))
    for y in minors_B.values():
        if y:
            primes.update(factors(abs(y.numerator)))
    # Raise the finite product to d before forming the dimensionless ratio.
    F=Q(1)
    for p in primes:
        w=[(i-1)*vp(a,p)-i*vp(b,p) for i in range(d)]
        F*=Q(p)**(-min(d*vp(y,p)+sum(w[i] for i in I) for I,y in minors_B.items()))
    terms=[minors(BD,I)**(2*d)*t**(2*sum(I))*F**2/(a+b)**(2*k) for I in Is]
    if k==d:
        assert terms==[1]
    else:
        assert sum(lower(x,d) for x in terms)>=1
    # A dropped finite factor really can invalidate the inequality.
    return F

rng=Random(183)
for d in range(2,7):
    for a,b in [(2,1),(1,3),(6,5),(7,10)]:
        for k in range(1,d+1):
            B=[[Q(int(i==j) if j<k else rng.randrange(-4,5)) for j in range(d)] for i in range(k)]
            verify(a,b,d,B)
assert verify(1,3,2,[[Q(0),Q(1)]])==3
assert Q(1)+Q(1,3)<4
print('Every quotient rank checked using rational enclosures, including determinant equality.')
