"""Exact regression tests for the local identities, not the asymptotic theorem."""
from itertools import combinations, permutations
from math import gcd, lcm, prod

def det(rows):
    (a,b,c),(d,e,f),(g,h,i)=rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

o,l,h,u=(0,0,0),(1,0,0),(0,1,0),(0,0,1)
for order in permutations((l,h,u)):
    assert abs(det(list(map(sub,order,(o,)+order[:2]))))==1
for pair in combinations((l,h,sub(h,l)),2):
    for t in (o,l,h):
        assert abs(det((*pair,sub(u,t))))==1
assert det((l,h,sub(h,l)))==0

for m in range(-7,8):
    for n in range(1,7):
        if gcd(m,n)>1 or m in (0,n): continue
        for G in range(n,50,n):
            v=m*G//n
            for J in range(-60,61):
                if J in (0,G,v): continue
                xs=sorted((0,G,J,v))
                H=xs[-1]-xs[0]
                K=abs(J-v)
                D=lcm(abs(v),abs(v-G),K)
                assert abs(m*(m-n))*G*K%D==0
                delta=prod(y-x for x,y in zip(xs,xs[1:]))
                full=prod(y-x for x,y in combinations(xs,2))
                assert full*n*n==abs(m*(m-n))*G**3*abs(J*(J-G))*K
                assert full<=delta*max(G,abs(v),abs(v-G))*H**2
# The dependent lift product overcounts at 2.
assert lcm(8,8,9)==72 and 8*8*9==576
print("Unimodular systems, line divisibility, distance bounds and controls checked.")
