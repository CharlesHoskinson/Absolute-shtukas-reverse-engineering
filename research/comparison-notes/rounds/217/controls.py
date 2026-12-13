"""Exact controls for the classification and rational half-line replay."""
from bernstein import coefficients, enclosure, exclude, mobius
from classify import x, classify, parts
from fractions import Fraction as Q
from sympy import Integer, Rational, cancel, diff, expand

# Check a translated and reflected rational coordinate at several interior points.
for s in (-1,1):
    for l in range(8):
        c=(2,3,-7,0,5)
        z=mobius(c,s,l,8)
        for v in [1,3,5]:
            den=8-l+(7-l)*v
            num=s*(l+(l+1)*v)
            assert sum(a*v**i for i,a in enumerate(z))==sum(a*num**i*den**(4-i) for i,a in enumerate(c))

# At a symmetry crossing the broad interval for w^2 must survive.
half=coefficients(Rational(1,2))
band=coefficients(x/4)
assert not exclude([half,half,band],[coefficients(x*(1-x))],1,0,2)
assert enclosure(coefficients(1/(2*x-1)),1,0,1) is None
# Normalization with two totally ramified finite fibers is required.
forms=classify()
assert (x**5,-(x-1)**5,x*(x**5-(x-1)**5).expand()) in forms or any(
    expand(A-x**5)==expand(B+(x-1)**5)==0 for A,B,U in forms)
assert {tuple(sorted(parts(g) for g in (A,B,A+B))) for A,B,U in forms}=={
    (1,1,4),(1,2,3),(2,2,2),(2,2,3)}
for A,B,U in forms:
    assert expand(U*diff(A,x)*B+(A+B-U)*diff(B,x)*A)==0
    assert cancel(A/(A+B))!=cancel(U/(A+B))
print('All four radical profiles, lift equations, symmetry box, poles and changes of variable checked.')
