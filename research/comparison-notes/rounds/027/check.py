"""Integer replay of the two pivots, and finite synthetic precision checks."""
from itertools import product
from math import gcd
from random import Random
from fractions import Fraction
rng=Random(27096)

def odd(a,p,t):
    a=Fraction(a)
    while a.numerator%p==0:a/=t
    return int(pow(a.numerator*pow(a.denominator,-1,p),(p-1)//2,p)!=1)

for a,b,expected in [(1,10,(0,1)),(15,10,(1,1)),(1,1,(0,0)),(15,1,(1,0))]:
    hits=[odd(a,3,Fraction(96,3440)),odd(a,5,Fraction(215,1536)),
          odd(b,7,Fraction(119,3440)),odd(b,17,Fraction(119,3440)),
          odd(a,43,Fraction(215,1536))]
    u,v=expected
    assert hits==[u,0,v,v,0]
    print('CB80 odd free bits',a,b,hits)

# Columns contain the y1, g, Y pairings. Solve the first two equations
# by inversion after dividing by four. Independently enumerate all odd
# pivot coefficients modulo sixteen with one free off-p or marked row.
def vec(a,b,y):
    return (4*(a+2*rng.randrange(8)),4*(b+2*rng.randrange(2)),16*(y+2*rng.randrange(2)))
def sub(x,a,u):
    return tuple(i-a*j for i,j in zip(x,u))
def coeff(z,u,v):
    a,b=u[0]//4,u[1]//4
    c,d=v[0]//4,v[1]//4
    x,y=z[0]//4,z[1]//4
    inv=pow(a*d-b*c,-1,16)
    return ((x*d-y*c)*inv%16,(y*a-x*b)*inv%16)
counts=[0,0]
for i,j,k,l in product(range(2),repeat=4):
 for _ in range(32):
    u,v=vec(1,0,i),vec(0,1,j)
    z,t=vec(0,1,j),vec(k,l,(k*i+l*j)%2)
    def q(x):
        a,b=coeff(x,u,v)
        w=sub(sub(x,a,u),b,v)
        assert w[0]%64==0 and w[1]%16==0 and w[2]%32==0
        return w[2]%64
    expected=q(z)%gcd(q(t),64)==0
    sols=set()
    for a,b in product(range(16),repeat=2):
        s=sub(sub(z,a,u),b,v)
        if s[0]%64 or s[1]%16: continue
        sols.add(s[2]%64)
    assert sols=={q(z)}
    ok=False
    for d in range(16):
        target=sub(z,d,t)
        for b in range(16):
            a=(target[0]//4-b*(v[0]//4))*pow(u[0]//4,-1,16)%16
            s=sub(sub(target,a,u),b,v)
            if s[1]%16==s[2]%64==0:ok=True
    assert ok==expected
    counts[int(ok)]+=1
assert all(counts)
print('synthetic modulus-64 systems, inconsistent and consistent',counts)
