"""Exact polynomial checks. Run with Python 3 and SymPy."""
from sympy import symbols, Poly, diff, expand, cancel, QQ
x=symbols('x')
def pol(f):return Poly(expand(f),x,domain=QQ)
def val(f):
    p=pol(f)
    return min((i for (i,),_ in p.terms() if p.nth(i)),default=10**6)
def test(A,C,U):
    A,C,U=map(expand,(A,C,U))
    B=C-A
    X,Y,Z=U,C-U,U-A
    d=pol(A).degree()
    c=pol(C).degree()
    assert d>c>0 and pol(B).degree()==d and pol(A).gcd(pol(C)).degree()==0
    W=diff(A,x)*B-A*diff(B,x)
    assert expand(diff(A,x)*B*C-Y*W)==0
    assert expand(diff(B,x)*A*C+X*W)==0
    e=val(A*C.subs(x,0)-C*A.subs(x,0))
    l=min(e,val(U*C.subs(x,0)-C*U.subs(x,0)))
    F=[pol(f) for f in (A,B,C)]
    s=sum(f.sqf_part().degree() for f in F)
    assert s>=d+e
    W2=diff(A,x,2)*diff(B,x)-diff(A,x)*diff(B,x,2)
    assert pol(W2).degree()==d+c-3 and val(W2)>=2*e+l-3
    total=0
    base=pol(1)
    for f in F:base*=f.sqf_part()
    for f,Q,R in zip(F,(Y*A,X*B,Z*C),(X*Z,Y*Z,X*Y)):
        repeated=f.gcd(f.diff()).sqf_part()
        total+=repeated.degree()
        P=expand(Q*R.subs(x,0)-R*Q.subs(x,0))
        assert P!=0 and val(P)>=l
        assert pol(P).rem(base*repeated).is_zero
        assert s+l+repeated.degree()<=2*d
    assert s+total>=d+2*e+l and 4*(e+l)<=3*d
    return d,e,l
for k in (1,2,3,6,9):
    t=x**k
    C=2*(1+3*t*t)
    assert test((1+t)**3,C,C*(1+t)/2)==(3*k,k,k)
# A conic with U/A at infinity equal to two. The A pencil collapses.
A=(1+x)**2
B=-(1-x)**2
C=A+B
U=2*x*(1+x)
X,Y,Z=U,C-U,U-A
assert expand(A*Y+X*Z)==0
assert expand(U*diff(A,x)*B+(C-U)*diff(B,x)*A)==0
print('Cubic and ramified covers passed. The conic control requires the degree hypothesis.')
