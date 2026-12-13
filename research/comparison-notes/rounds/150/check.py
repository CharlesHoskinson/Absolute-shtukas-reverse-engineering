"""Small examples for the height argument. Run with Python 3 and SymPy."""
from fractions import Fraction
from math import gcd
from sympy import Matrix, Poly, symbols, factorint

x,y = symbols('x y')

def column(f, degree):
    f = Poly(f, x, y)
    return [f.nth(i, degree-i) for i in range(degree+1)]

def check(C, E, d, e, a, b):
    k = d+2*e-1
    columns = [column(f*x**i*y**(n-i),k)
               for f,n in [(C,e-1),(E,d+e-1)] for i in range(n+1)]
    M = Matrix(columns).T
    r = M.det()
    assert r and gcd(a,b) == 1
    c,v = [int(f.subs({x:a,y:b})) for f in (C,E)]
    assert v and c % v == 0 and r % v == 0
    for j,q in [(0,b),(k,a)]:
        coeff = M.adjugate()[:,j]
        u = sum(coeff[i]*a**i*b**(e-1-i) for i in range(e))
        w = sum(coeff[i+e]*a**i*b**(d+e-1-i) for i in range(d+e))
        assert r*q**k == u*c+w*v
        assert abs(q**k) <= abs(u*(c//v)+w)

# T=x/y, P=x/(y-40x), at 3/128. The grid moduli are 3,5,8.
assert 48 % (3*8) == (128-48) % (5*8) == 0
assert Fraction(3,128-40*3) == Fraction(48,128)
check(x*y,y-40*x,1,1,3,128)
# Repeated denominator and a gap of degree two.
check(x**2*y**2,(y-2*x)**2,2,2,2,5)
# If integrality is removed, the same degree-one chart admits parameters
# of unbounded height with both values strictly inside (0,1).
for m in (100,1000,10000):
    assert 0 < Fraction(1,m-40) < 1 and m % (m-40)
# T=x/y and constant P=3/8 require support in 3 and 5 respectively.
# Varying P removes this restriction on the union.
for a,b,u in [(3,128,48),(13,256,208),(1,81,21)]:
    p = Fraction(u,b)
    assert set(factorint(a)) <= set(factorint(p.numerator))
    assert set(factorint(b-a)) <= set(factorint(p.denominator-p.numerator))
print("Resultant cancellation, a sporadic grid lift and support controls checked.")
