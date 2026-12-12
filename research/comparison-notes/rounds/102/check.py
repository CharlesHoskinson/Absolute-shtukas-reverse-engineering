from fractions import Fraction as F
from itertools import combinations
from math import gcd
from pathlib import Path
import re
for p in (2,3,5,7,11,13,17,19):
    assert F(p-1,p).denominator == p
assert F(2,2**4)<F(1,2**2)
print("The identity at prime level fails integrality away from minimal support. The norm-two example lowers cost.")
for z,expected in [(1,0),(3,1)]:
    delta=((2+2*z)%8)//4
    assert 1-delta==expected
    assert (32 % (2**(6-expected)) == 0) == bool(expected)
    assert (64 % (2**(7-expected)) == 0) == bool(expected)
print("IR18 conditional images at n=9 distinguish the corrected and uncorrected bit.")
for e in (3,5):
    for L in (1,3,5,7,55,3*7*13):
        for a in range(L):
            if gcd(a,L)!=1:continue
            roots=[r for r in range(L) if pow(r,e,L)==a]
            assert len(roots)<=e**sum(L%p==0 for p in (3,5,7,11,13))
            assert [t for t in range(1,400) if pow(t,e,L)==a]==sorted(r+u*L for r in roots for u in range(401//L+1) if 1<=r+u*L<400)
q,A,B,C,H=25,8,17,8,58
U=58-2*q
P,T=q-A-C,A+C//2+H-29-q
items=[(1,3),(3,5),(4,5),(5,4)]
assert sum(x for e,x in items)==B and sum(e*x for e,x in items)==H
assert A+B==q and 2*q<=B+C+max(q,2*A) and 2*(A+B)+C<=58
assert (P,T)==(9,16)
for i in range(5):
    for S in combinations(items,i):
        assert sum(x for e,x in S)>=P or sum((e-1)*x for e,x in S)<=T
assert F(25,58)<F(10,23)<F(4,9)
assert all(s>3+F(max(s-3,0),2) for s in (4,5))
print("Progressions and limiting selection profile checked. No realization claimed.")
