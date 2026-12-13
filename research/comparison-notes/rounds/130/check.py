"""Exact controls for the affine action and concentration inequalities."""
from itertools import product
from fractions import Fraction as F
from collections import Counter
from sympy import eye, Matrix, symbols, expand
X=symbols('X')
def vector(a,b,c):
    return Matrix([[0,a,c*X],[0,0,b],[0,0,0]])
def element(a,b,c):
    g=eye(3)
    g[0,1]=-c*X
    return g,vector(a,b,c)*g
def mul(g,h):
    a,b=g
    c,d=h
    return a*c,b*c+a*d
def act(g,x):
    a,b=g
    return ((b+a*x)*a.inv()).applyfunc(expand)
cube=list(product(range(2),repeat=3))
for t in cube:
    g=element(*t)
    assert act(g,vector(0,0,0))==vector(*t)
    assert act(g,vector(0,1,0))==vector(t[0],t[1]+1,0)
    for u in cube:
        h=element(*u)
        x=vector(2,-3,5)
        assert act(mul(g,h),x)==act(g,act(h,x))
for normal in product(range(-2,3),repeat=3):
    if any(normal):
        assert max(Counter(sum(a*b for a,b in zip(normal,t)) for t in cube).values())<=4
print("Origin cube and translated plane checked")
# Partial matches of uniform lists of translations with duplicate indices.
for g in product(range(-1,2),repeat=3):
    cap=max(Counter(g).values())
    for U in product(range(-1,2),repeat=4):
        C=Counter(U)
        missed=sum(4-sum((C & Counter(t+u for u in U)).values()) for t in g)
        assert len(g)*max(C.values())<=len(U)*cap+missed
print("Reverse matching bound checked with multiplicities")
for word in product('FR',repeat=10):
    p=F(1,2)
    for op in reversed(word):
        if op=='R':
            p+=F(1,8*len(word))
        else:
            p=F(3,16)/(1-p)
            assert p<=F(1,2)
        assert p<=F(5,8)
assert F(3,16)/(1-F(5,8))==F(1,2)
print("Alternating paths and endpoint equality checked")
