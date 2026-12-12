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
        assert j==0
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
def diff(a,b,c=0):
    def h(t,w):
        return add((a,mul(d,pw(t,7),pw(w,5))),(b,mul(pw(t,10),pw(w,25))),(c,mul(d,pw(t,5),pw(w,25))))
    return add((1,h(add((1,T),(1,f)),add((1,W),(1,g)))),(-1,h(T,W)))
z1=diff(1,0)
z2=add((1,diff(0,9,2)),(1,phi2(z1,1)))
assert z2==add(term(10,4,25,1,0,1,0),term(20,3,25,1,0,2,0),
    term(-5,10,24,1,0,0,1),term(-10,10,23,1,0,0,2),
    term(-7,9,25,1,0,1,0),term(6,8,25,1,0,2,0))
z3=phi2(z2,1)
assert z3==add(term(-5,0,124,2,0,0,1),term(7,24,125,1,0,1,0),term(9,23,125,1,0,2,0))
z=add((1,z1),(1,z2),(1,z3))
assert all(not triple(w) for w in (z1,z2,z3,z))
assert not phi2(z3,1) and add((1,z),(-1,phi2(z,1)))==diff(1,9,2)
print('Free W expansion, three triple identities, two-chart equation checked')
good=[]
for c in range(25):
    q=add((1,diff(0,9,c)),(1,phi2(z1,1)))
    t=phi2(q,1)
    assert t.get((24,125,0,0,1,0),0)==(5*c-35)%25
    if min(map(level,t))>=2:good.append(c)
assert good==[2,7,12,17,22]
print('Degree 125 obstruction detected in 20 of 25 correction choices')
from itertools import product
for a,b,c in product(range(5),repeat=3):
    for x,y,z in product(range(5),repeat=3):
        s=a*x+b*y+c*z
        image={(5*s*r)%25 for r in range(5)}
        assert image==({0} if s%5==0 else set(range(0,25,5)))
print('15625 three-block residue tests, both zero and nonzero images')
