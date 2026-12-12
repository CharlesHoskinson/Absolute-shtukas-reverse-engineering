"""Exact finite tests of the paired test and marked change of basis."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

def order(x,p):
    assert x
    n=0
    a,b=Q(x).as_integer_ratio()
    while a%p==0:
        a//=p
        n+=1
    while b%p==0:
        b//=p
        n-=1
    return n

def series(t,odd):
    return sum(Q(t**n*sum(j**5 for j in range(1,n+1) if n%j==0),n)
               for n in range(1,14,2 if odd else 1))

def check(p,d):
    depths=(d,d+1,p*d)
    rows=[]
    for r in depths:
        t=2*p**r
        rows.append((16*series(t,True)/p,(-384*series(t*t,False)+192*series(t**4,False))/p))
    c=int(p==3)
    for signs in product((-1,1),repeat=3):
        for s in [tuple(r-1 for r in depths),*product(range(3),repeat=3)]:
            scaled=[(x*sgn*Q(p)**(a-r+1),z*Q(p)**(a-r+1)) for (x,z),sgn,a,r in zip(rows,signs,s,depths)]
            cols=[(x-Q(2*p**d,2+p**d)*z,z) for x,z in scaled]
            m=min(order(x,p) for x,z in cols)
            minors=[order(x*w-y*z,p) for (x,z),(y,w) in combinations(cols,2)]
            assert minors==[s[i]+s[j]+depths[i]+c for i,j in combinations(range(3),2)]
            b=min(minors)-m
            assert b>=d+c
            if max(s)==0: assert b==d+c
            if s==tuple(r-1 for r in depths): assert b==2*d+c

for p in (3,5,7,11,17,43):
    for d in range(1,8):
        check(p,d)
print('9408 signed and weighted triples verified with 13-index AP35 truncations')
assert gcd(4*24*(13**6-1),5)==1
count=0
for i,j in product(range(25),repeat=2):
    if i%5 or not i or not j%5: continue
    l=-i-j
    assert (i+2*j)*2-(-2*i)*(-1)==4*j
    assert (2*i,(i+2*j)-3*i+2*i,-(i+2*j)-3*i+2*i)==(2*i,2*j,2*l)
    assert (j-l)%5
    count+=1
print(count,'simple-contact residue pairs mod 25 and smoothing unit checked')
