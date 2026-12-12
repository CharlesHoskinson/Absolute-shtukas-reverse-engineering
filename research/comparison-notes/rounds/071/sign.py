"""Compute in the filtered two-chart presentation through Nygaard level 3."""
from math import comb
from functools import lru_cache
from collections import Counter
# (T,W,d,J,f,g) where T'=T+f and W'=W+g
O=(0,)*6
def mono(i):
    return {tuple(int(j==i) for j in range(6)):1}
T,W,d,J,f,g=map(mono, range(6))
one={O:1}
def level(m):return sum(m[2:])
def add(*pairs):
    out=Counter()
    for c,a in pairs:
        for m,v in a.items():out[m]+=c*v
    return {m:c%25 for m,c in out.items() if c%25}
@lru_cache(None)
def reduce(m):
    t,w,i,j,a,b=m
    if level(m)>=4:return {}
    if w>=75:return reduce((t,w-75,i,j+1,a,b))
    if t>=25:return add((5,reduce((t-25,w,i,j,a,b))),(-1,reduce((t-25,w,i+1,j,a,b))))
    return {m:1}
def mul(*args):
    out=one
    for r in args:
        out=add(*[(u*v,reduce(tuple(i+j for i,j in zip(m,n)))) for m,u in out.items() for n,v in r.items()])
    return out
def pw(r,n):return mul(*([r]*n))
def deltaf(t,x):
    return add(*[(comb(5,i)//5,mul(pw(t,5-i),pw(x,i))) for i in range(1,5)])
def phi2(z,u):
    assert all(level(m)>=2 for m in z)
    out={}
    for (t,w,i,j,a,b),v in z.items():
        n=i+j+a+b
        part=mul(pw(T,5*t),pw(W,5*w),pw(deltaf(T,f),a),pw(deltaf(W,g),b))
        out=add((1,out),(v*5**(n-2)*(-5*u)**j,mul(part,pw(W,125*j))))
    return out
def triple(z):
    # z(T,W;f,g)+z(T+f,W+g;i,j)-z(T,W;f+i,g+j)
    r=Counter()
    def put(t,w,k,l,a,b,c,e,v):
        if k+l+a+b+c+e<4:r[t,w,k,l,a,b,c,e]+=v
    for (t,w,k,l,a,b),v in z.items():
        put(t,w,k,l,a,b,0,0,v)
        for x in range(min(t,3)+1):
            for y in range(min(w,3)+1):
                put(t-x,w-y,k,l,x,y,a,b,v*comb(t,x)*comb(w,y))
        for x in range(a+1):
            for y in range(b+1):
                put(t,w,k,l,x,y,a-x,b-y,-v*comb(a,x)*comb(b,y))
    return {m:v%25 for m,v in r.items() if v%25}
def term(c,t,w,i,j,a,b):return c,{(t,w,i,j,a,b):1}
def diff(a,b):
    def h(t,w):
        return add((a,mul(d,pw(t,6),pw(w,5))),(b,mul(pw(t,5),pw(w,25))))
    return add((1,h(add((1,T),(1,f)),add((1,W),(1,g)))),(-1,h(T,W)))
z1=diff(1,0)
z2=add((1,diff(0,-6)),(1,phi2(z1,1)))
assert z2==add(term(-5,5,24,1,0,0,1),term(-10,5,23,1,0,0,2),
               term(-6,4,25,1,0,1,0),term(-12,3,25,1,0,2,0))
for u in range(1,25):
    if u%5==0:continue
    z3=phi2(z2,u*u)
    assert z3==add(term(5,0,49,1,1,0,1),term(-6,24,50,0,1,1,0),term(3,23,50,0,1,2,0))
    z=add((1,z1),(1,z2),(1,z3))
    assert not phi2(z3,u*u)
    assert all(not triple(v) for v in (z1,z2,z3,z))
    assert add((1,z),(-1,phi2(z,u*u)))==diff(1,-6)
    assert add((1,z1),(1,z2),(-1,phi2(add((1,z1),(1,z2)),u*u)))!=diff(1,-6)
    for j in range(1,4):
        assert all(comb(k,j)%25==0 for k in (25,75))
print('20 unit residues, joint cochains and triples checked, deleting z3 detected')
# The two chains of exponents for t^2 b - b^5.
from fractions import Fraction
for e in (0,1):
    a=Fraction(e,5)
    for k in range(30):
        assert a==Fraction(1,2)-(Fraction(1,2)-Fraction(e,5))/5**k
        assert a.denominator==5**(k+e) and a<Fraction(1,2)
        a=(a+2)/5
print('Two forced exponent chains through 30 steps')
for a in (2,3):
    for v in range(1,5):
        for k in range(1,5):
            possible=[j for j in range(5) if j*a*a*k%5==a*k%5]
            assert len(possible)==1 and possible[0]==pow(a,-1,5)
            assert (1-possible[0])*v%5
print('32 tame conjugation cases, valuation obstruction checked')
