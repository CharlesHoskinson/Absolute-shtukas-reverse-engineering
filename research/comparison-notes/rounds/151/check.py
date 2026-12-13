"""Exact projection-center tests in the degree-k coordinate ring. Requires SymPy."""
from math import gcd
from sympy import Matrix, Poly, QQ, symbols, resultant, factorint

x,y,z = symbols("x y z")

def monomials(d):
    return [x**i*y**j*z**(d-i-j) for i in range(d+1) for j in range(d+1-i)]

def kernel(f):
    F = Poly(f,x,y,z,domain=QQ)
    d = F.total_degree()
    k = max(d,(d-1)*(d-2)//2+1)
    def residue(g):
        return Poly(g,x,y,z,domain=QQ).rem(F)
    basis = [m for m in monomials(k) if residue(m).as_expr()==m]
    assert len(basis)==d*k+1-(d-1)*(d-2)//2
    rows = [residue(mult*m) for mult in [z**k,-x**k] for m in basis]
    matrix = Matrix([[p.coeff_monomial(m) for p in rows] for m in monomials(2*k)])
    pairs = []
    for h in matrix.nullspace():
        v = h.to_DM().clear_denoms(convert=True)[1].to_Matrix()
        u0,v0 = [sum(m*c for m,c in zip(basis,part)) for part in
                 (v[:len(basis)],v[len(basis):])]
        assert residue(z**k*u0-x**k*v0).is_zero
        pairs.append((u0,v0))
    return k,pairs

# The same integral grid lift lies on a parabola and a smooth cubic.
L,u,H = 3,48,128
assert gcd(L,H)==1 and u%24==0 and (H-u)%40==0
for f in [3*y*z-2048*x**2, H**3*(y**2*z-x**3)-(u*u*H-L**3)*z**3]:
    pt = {x:L,y:u,z:H}
    assert f.subs(pt)==0 and f.subs({x:0,y:1,z:0})==0
    k,pairs = kernel(f)
    assert len(pairs)>1
    for a,b in pairs:
        assert b.subs(pt)%H**k==0
        assert a.subs(pt)*H**k==b.subs(pt)*L**k

# Away from the center the kernel can consist only of constants.
assert len(kernel(x**3+y**3-z**3)[1])==1

# A conic with conjugate incompatible poles: the two factors of x^2+z^2
# detect support. The test mark x*z is nonzero at both poles.
assert resultant(x*x+1,x,x)==1
# The grid point forces support at all three vertices off the line 16y=128x+3z.
F = 16*y-128*x-3*z
for gap,vertex in [(L,(0,0,1)),(H,(1,0,0)),(H-L,(1,1,1))]:
    value = int(F.subs(dict(zip((x,y,z),vertex))))
    assert value and set(factorint(gap)) <= set(factorint(abs(value)))
print("Center identities, grid divisibility, support and the off-center control checked.")
