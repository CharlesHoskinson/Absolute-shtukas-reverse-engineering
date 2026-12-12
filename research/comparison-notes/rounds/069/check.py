"""Exact coefficient, exponent and finite-slope controls, not a cohomology solver."""
from math import comb,gcd
from itertools import product
def add(*pairs):
    out={}
    for c,p in pairs:
        for m,v in p.items():
            if m[0]//25+m[1]//25<2:out[m]=(out.get(m,0)+c*v)%5
    return {m:v for m,v in out.items() if v}
def at(p,i,j):return p.get((i,j),0)
def divphi(p):
    # Work in F5[T,X]/(T^25,X^25)^2. Use P(-d)=-1 and P(F)=-1+X^25.
    out={}
    for (i,j),v in p.items():
        if i>=25:terms={(5*(i-25),5*j):-1}
        elif j>=25:terms={(5*i,5*(j-25)):-1,(5*i,5*(j-25)+25):1}
        else:raise ValueError('outside conormal ideal')
        out=add((1,out),(v,terms))
    return out
def dt(p):return {(i-1,j):v*i%5 for (i,j),v in p.items() if i%5}
def shift(p):return add((1,{(i+4,j):v for (i,j),v in p.items()}))
# Check delta(F) through X^49 in the integral lift H=1+X.
assert ((6**5-6)//5)%5==4 and 6**4%5==1
assert all(comb(25,i)%5==0 for i in range(1,25))
assert all(comb(25,i)%25==0 for i in [1,2,3])
cases=0
for i,j in product(range(50),repeat=2):
    if i//25+j//25!=1:continue
    r={(i,j):1}
    r5=divphi(r)
    u5=shift(divphi(dt(r)))
    assert at(r5,30,0)==at(u5,29,0) and at(r5,5,25)==at(u5,4,25)
    if all(a>=25 or b>=25 for a,b in r5):
        assert set(divphi(r5))<={(0,0),(25,0),(0,25)}
    cases+=1
assert cases==1250
print(cases,'monomial inputs to the mixed coefficient test')
for i,j in product(range(50),repeat=2):
    assert not set(dt({(i,j):1})).intersection([(29,0),(4,25),(24,0)])
# Two distinct necessary constraints. Neither control asserts existence of a class.
def chain(r):
    q=divphi(r); t=divphi(q)
    return t,divphi(t)
assert chain({(31,0):4})==({(25,0):4},{(0,0):1})
assert chain({(30,0):1,(0,25):1,(25,0):4})==({(0,25):1},{(0,0):4,(0,25):1})
# Verify exact surviving residue in the two-test system
assert [(r,s) for r,s in product(range(5),repeat=2) if r==0 and (r+s)%5==0]==[(0,0)]
print('single-factor witness fails T test, pure X control fails final test')
assert {j for j in range(1,1001) if 4*j+50<=175 and j%5}=={j for j in range(1,32) if j%5}
assert [j for j in range(1,32) if j%5 and 10+4*j<=35]==[1,2,3,4,6]
assert [j for j in range(1,32) if not j%5 and j%25]==[5,10,15,20,30]
print('paired indices and strict tail thresholds checked')
def gap(k,w,n,j):return sum(a*((j*b-1)%n+1) for a,b in zip(w,k))
samples=exact=better=0
for k in product(range(1,9),repeat=3):
    g=gcd(*k)
    for w in [(1,1,1),(2,3,4)]:
        b=sum(a*c for a,c in zip(w,k))
        for n in (2,3,5,7,11,13,24,30,49,73,120,197):
            h=gcd(n,g)
            m=min(gap(k,w,n,j) for j in range(n))
            assert m*g<=h*b
            if n*g*g*min(w)>h*b*max(k):
                assert m*g==h*b
                exact+=1
                better+=int(m<gap(k,w,n,1))
            samples+=1
assert min(gap((1,4),(1,1),5,j) for j in range(5))==5
assert min(gap((1,5),(1,1),3,j) for j in range(3))<6
print(samples,'weighted slope tests,',exact,'in the sufficient range,',better,'strict improvements over j=1 there')
for m in range(2,101):
    assert (124<25*m)==(m>=5)
    assert 125*(m-1)>=25*m
    assert comb(25*m,1)%25==0 and all(comb(25*m,k)%25==0 for k in (2,3))
assert 125%25==0
print('boundary at five blocks, including degree 124 below the equation, checked')
