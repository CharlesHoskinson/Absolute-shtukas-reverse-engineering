"""Exact polynomial and dyadic controls for the balanced support bound."""
from math import gcd
from sympy import Poly, symbols, cancel, diff, expand
X = symbols('X')

def order(p):
    return min(i for (i,),c in Poly(p,X).terms() if c)

def count(p):
    return Poly(p,X).sqf_part().degree()

def inspect(P,Q,L,R):
    r = order(P+Q)
    assert Poly(P+Q,X).degree()==r and r>0
    assert Poly(P,X).gcd(Poly(Q,X)).degree()==0
    assert Poly(L,X).gcd(Poly(R,X)).degree()==0
    assert count(L*P)==count(P) and count(R*Q)==count(Q)
    s = Poly(P,X).degree()-Poly(P-Q,X).degree()
    s0 = Poly(L,X).degree()-Poly(L-R,X).degree()
    r0 = order(L+R)
    assert s0>=s>0 and r0>=r
    e = Poly(L+R,X).degree()-r0-count(L+R)+1
    B = Poly(P*Q,X).sqf_part()
    t = B.degree()
    z = t-count(L*R)
    V = Poly(cancel(B.as_expr()*(diff(L,X)/L-diff(R,X)/R)),X)
    assert t-s0-1==V.degree()>=r0-1+e+z
    return r,s,r0,s0,t,e,t-r0-e-s

for P,Q in [(X-1,X+1),(X**2-1,X**2+1),((X-1)**2,X**2+2*X-1)]:
    for k in (1,3,5):
        r,s,r0,s0,t,e,cost = inspect(P,Q,P**k,Q**k)
        assert (r0,s0,e,cost)==(r,s,0,0)
        for n in (6,9,15):
            a,b = (int(f.subs(X,2**n)) for f in (P,Q))
            g = gcd(a,b)
            a,b = a//g,b//g
            H = a**k+b**k
            assert H%32==0 and H%(a+b)==0 and (a*(H//(a+b)))%2
        print("r,s,k",r,s,k)
# Extra support can break proportionality without meeting the conductor bound.
P = (X-1)*(X-2)*(3*X+2)
Q = -P.subs(X,-X)
L = (X-1)*(X-2)**7*(3*X+2)**3
R = -L.subs(X,-X)
row = inspect(P,Q,L,R)
assert row == (3,1,3,1,6,0,2)
print("Unequal powers pay two extra degrees",row)
# Proportional log derivatives alone do not force the desired integer power.
assert expand((X-1)**3+(X+1)**3) == 2*X**3+6*X
