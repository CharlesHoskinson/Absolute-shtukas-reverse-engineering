"""Check the genus-three cover and the need to exclude branch reduction."""
from sympy import symbols, discriminant, factor, gcd, Poly

v,a,b = symbols('v a b')
f = v*(v**3-a)*(v**3-b)
assert factor(discriminant(f,v)) == 729*a**4*b**4*(a-b)**6
for p in (5,7,11,13,17,19):
    for i,j in ((1,2),(2,3),(1,p-1)):
        F = Poly(f.subs({a:i,b:j}),v,modulus=p)
        assert gcd(F,F.diff()).degree()==0
        for x in range(1,p):
            if x in (i,j):
                continue
            for y in range(p):
                if (y*y-x*(x-i)*(x-j))%p:
                    continue
                # All three geometric roots at once, even for nonsplit cubics.
                rel = Poly(v**3-x,v,modulus=p)
                assert gcd(rel,rel.diff()).degree()==0
                assert (F*Poly(v**2,v,modulus=p)-Poly(y*y,v,modulus=p)).rem(rel).is_zero
    bad=Poly(v**3,v,modulus=p)
    assert gcd(bad,bad.diff()).degree()>0
print("Cover discriminant, finite-field fibers and branch control checked.")
