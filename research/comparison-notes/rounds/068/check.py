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
    if w>=25:return reduce((t,w-25,i,j+1,a,b))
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
        out=add((1,out),(v*5**(n-2)*(-5*u)**j,part))
    return out
def h(t,w,A=1,B=-1,C=1):
    return add((A,mul(d,pw(t,6),w)),(B,mul(pw(t,5),pw(w,5))),(C,mul(d,pw(w,5))))
def diff(*args):
    return add((1,h(add((1,T),(1,f)),add((1,W),(1,g)),*args)),(-1,h(T,W,*args)))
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
# Compare explicit cochains against the two-chart operator.
z1=diff(1,0,0)
z2=add(term(5,0,4,1,0,0,1),term(10,0,3,1,0,0,2),
       term(-1,5,4,1,0,0,1),term(-2,5,3,1,0,0,2),
       term(-6,4,5,1,0,1,0),term(-12,3,5,1,0,2,0),term(-5,4,4,1,0,1,1))
z3=add(term(1,0,24,1,0,0,1),term(12,0,23,1,0,0,2),
       term(-6,24,0,0,1,1,0),term(3,23,0,0,1,2,0))
z=add((1,z1),(1,z2),(1,z3))
assert all(level(m)>=2 for m in z)
assert all(not triple(part) for part in [z1,z2,z3,z])
assert triple(add((1,z2),term(5,4,4,1,0,1,1)))
print('Triple identity checked separately on three cochains. Cross-term deletion detected.')
for u in range(1,25):
    if u%5==0:continue
    assert add((1,diff(0,-1,1)),(1,phi2(z1,u)))==z2
    assert phi2(z2,u)==z3 and not phi2(z3,u)
    assert add((1,z),(-1,phi2(z,u)))==diff()
    assert all(diff(*c)!=diff() for c in [(0,-1,1),(1,0,1),(1,-1,0)])
    # Verify both changes of the defining equations and the divided
    # change of orientation using the binomial expansion before truncating.
    for x,y in [(T,f),(W,g)]:
        assert pw(add((1,x),(1,y)),25)==pw(x,25)
        for i in range(1,26):
            assert comb(25,i)*5**(i-1)%25==0
print('20 unit residues, two-chart equation, divided orientation and three summand deletions checked')
# Enumerate coefficient choices for this fixed ansatz by the triangular
# procedure. A failure means this procedure fails, not nonexistence.
a,b,c=[diff(*v) for v in [(1,0,0),(0,1,0),(0,0,1)]]
p=phi2(a,1)
good=[]
for i in range(25):
    for j in range(25):
        for k in range(25):
            r=add((i,p),(j,b),(k,c))
            if any(level(m)<2 for m in r):continue
            r=phi2(r,1)
            if any(level(m)<2 for m in r):continue
            if not phi2(r,1):good.append((i,j,k))
assert (1,24,1) in good
assert all((i+j)%5==0 and (i-k)%5==0 for i,j,k in good)
print(len(good),'coefficient triples survive the triangular procedure')
