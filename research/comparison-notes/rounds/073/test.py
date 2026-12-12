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
    if w>=50:return add((1,reduce((t,w-50,i,j+1,a,b))),(5*B,reduce((t,w-25,i,j,a,b))))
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
        if j:part=mul(part,pw(deltaJ,j))
        out=add((1,out),(v*5**(n-2),part))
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

def diff(a,b,c):
    def h(t,w):
        return add((a,mul(d,pw(t,6),pw(w,2))),(b,mul(add((1,d),(-1,pw(t,5))),pw(w,10))),(c,mul(d,pw(t,5),pw(w,5))))
    return add((1,h(add((1,T),(1,f)),add((1,W),(1,g)))),(-1,h(T,W)))
def build(B,V):
    global deltaJ
    reduce.cache_clear()
    deltaJ=add((-5*V,one),(-B,pw(W,125)),(5*B,pw(W,225)))
    z1=diff(1,0,0)
    z2=add((1,diff(0,1,B)),(1,phi2(z1,1)))
    z3=phi2(z2,1)
    return z1,z2,z3
for B in range(25):
    for V in range(5):
        z1,z2,z3=build(B,V)
        z4=phi2(z3,1)
        assert z3==add(term(-5*B,0,24,1,0,0,1),term(-10*B,0,23,1,0,0,2),
              term(2,0,49,1,0,0,1),term(24,0,48,1,0,0,2),
              term(-6,24,0,0,1,1,0),term(3,23,0,0,1,2,0))
        assert z4==add(term(-5*B,0,24,0,2,0,1))
        assert not phi2(z4,1)
        assert all(not triple(q) for q in (z1,z2,z3,z4))
        z=add((1,z1),(1,z2),(1,z3),(1,z4))
        assert add((1,z),(-1,phi2(z,1)))==diff(1,1,B)
        if B%5:
            assert z4 and min(map(level,phi2(add((1,z2),(-1,diff(0,0,B))),1)))==1
print('125 parameter pairs, four overlap identities, triple checks and correction controls')
from itertools import product
for u,v,c,e in product(range(5),repeat=4):
    image={(r*(c*u+e*v)+s*(c+e)*u*v)%5 for r,s in product(range(5),repeat=2)}
    want=any((c*(u==i)+e*(v==i))%5 for i in range(1,5))
    assert image==(set(range(5)) if want else {0})
print('625 two-factor residue configurations classified')
