"""Exact scalar and truncated polynomial checks. No absolute descent is simulated."""
from random import Random
from fractions import Fraction
rng=Random(6705)
def bound(v,l):
    if l==1:return 10*(v+1)
    if l<5:return 10*v*l
    if l==5:return 10*(1+v)
    return 2*v*l+10*(l%5!=0)
for v in range(2,51):
    low={l for l in range(1,501) if bound(v,l)<=35}
    assert low==({1,5,6} if v==2 else set())
    assert min(bound(v,l) for l in range(1,501))>=30
assert bound(2,1)==30 and bound(2,5)==30 and bound(2,6)==34
def move(w):return min(5*(w-2),1+5*(w-3))
assert move(Fraction(7,2))==Fraction(7,2)
for e in range(1,151):
    for j in range(1,32):
        x=Fraction(7,2)+Fraction(j,e)
        assert move(x)>x
        for m in range(4,16):assert 5*(m-3)>m
print('24500 contact bounds, residual indices 1 5 6 at contact two, strict cutoff control')
# Test the conormal derivative modulo (25,Y^5) by ordinary polynomial
# differentiation. Under Y -> Y+f keep the coefficient of f.
from math import comb
for l in range(201):
    derivative=[(comb(l,1) if l==i+1 else 0)%25 for i in range(5)]
    assert any(derivative)==(1<=l<=5)
    if any(derivative) and not any(derivative[:4]):assert l==5
for e in (20,100,500,2500):
    for t in range(e):
        assert (5*t>=e)==(t>=e//5)
print('201 derivative monomials and 3120 first Frobenius orders')
# In Z/25[X], lifts of a fifth power represent Teichmuller lifts
# of that power after passage to the perfected coefficient ring.
def add(*terms):
    r={}
    for k,f in terms:
        for i,x in f.items():r[i]=(r.get(i,0)+k*x)%25
    return {i:x for i,x in r.items() if x}
def mul(a,b):
    r={}
    for i,u in a.items():
        for j,v in b.items():r[i+j]=(r.get(i+j,0)+u*v)%25
    return {i:x for i,x in r.items() if x}
def fifth(a):
    sq=mul(a,a)
    return mul(mul(sq,sq),a)
def lift(lo,hi):return add((1,fifth(lo)),(5,fifth(hi)))
def sample(k):return {i:rng.randrange(5) for i in range(k,k+4)}
miss=0
for _ in range(250):
    d0={2:1}; d1=sample(0); b0=sample(2); b1=sample(0)
    d=lift(d0,d1); b=lift(b0,b1)
    z=mul(mul(d,d),b)
    z0=mul(mul(d0,d0),b0)
    z1=add((1,mul(mul(d0,d0),b1)),(2,mul(mul(d0,d1),b0)))
    assert z==lift(z0,z1)
    miss+=z!=lift(z0,mul(mul(d0,d0),b1))
assert miss>200
print('250 length-two products, dropping the cross term failed',miss,'times')
