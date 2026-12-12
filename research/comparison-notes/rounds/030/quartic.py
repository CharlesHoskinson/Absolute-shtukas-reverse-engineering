"""Exact cochain primitive and tame evaluations. Exponents in 1/16 units."""
from symbol import F, U, vec
from itertools import product
from functools import lru_cache
from math import prod
from collections import Counter
mu=F(119,215)
terms=[(F(t),j) for t,j in zip('1/5 2/5 1/7 2/7 3/7 1/17 2/17 3/17 5/17 1/43 3/43 8/43'.split(),[3,1,2,3,2,3,1,3,1,2,1,3])]
def exp(n):
    v=[]
    for p in U[1:]:
        i=0
        while n%p==0:i+=1;n//=p
        v.append(i)
    assert n==1
    return v
def ex(x):return tuple(a-b for a,b in zip(exp(x.numerator),exp(x.denominator)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
m=ex(mu);l=ex(F(21))
R=[[(a*b-sum(w*ex(t)[i]*ex(1-t)[j] for t,w in terms))%4 for j,b in enumerate(l)] for i,a in enumerate(m)]
assert all(R[i][j]==R[j][i] for i in range(6) for j in range(6))
assert all(R[i][i]%2==0 for i in range(6))
def fix(k):
    return (-sum(R[i][j]*k[i]*k[j] for i in range(6) for j in range(i))-k[3]**2-k[5]**2)%4
def check():
    for c in (1,3,5,7):
        for i,j,a,b in product(range(6),range(6),range(8),range(8)):
            u=[a*int(i==r) for r in range(6)]
            v=[b*int(j==r) for r in range(6)]
            w=[(x+c*y)%8 for x,y in zip(u,v)]
            assert (fix(u)+fix(v)-fix(w)-a*b*c*R[i][j])%4==0
if __name__=='__main__':
    check()
    print('R',R)
