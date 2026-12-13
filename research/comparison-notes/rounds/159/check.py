"""Reproduce the elementary local tests for the A50 obstruction."""
from fractions import Fraction as F
from sympy import symbols, resultant, factorint, expand

a,z = symbols('a z')
P = 215*(a*a-1)**2-96
D = -5*(11*a*a+2*a-5)
assert factorint(resultant(P,D,a)) == {2:12,5:4,31:2}
def roots(p):
    return [i for i in range(p) if P.subs(a,i)%p==0]
assert len(roots(31))==4
assert [i for i in roots(31) if D.subs(a,i)%31==0]==[22]
for p in [7,17]:
    assert len(roots(p))==3
    assert all(D.subs(a,i)%p in {j*j%p for j in range(1,p)} for i in roots(p))
assert roots(3)==[1,2] and all(D.subs(a,i)%3 for i in roots(3))
assert (-11*96*pow(43,-1,5))%5==3
assert pow(3,2,5)==4 and (-55-17**2)%43==0
assert 119%5 and 215%5==0 and 215%25
def v2(x):
    y=F(x)
    def order(n):
        n=abs(n)
        return (n & -n).bit_length()-1
    return order(y.numerator)-order(y.denominator)
def minimum(poly):
    # Reduce modulo z^2=6/215, then use v_2(z)=1/2.
    vals=[F(0),F(0)]
    for (i,),c in expand(poly).as_poly(z).terms():
        vals[i%2]+=F(c)*F(6,215)**(i//2)
    return min(v2(c)+F(i,2) for i,c in enumerate(vals) if c)
b=1+2*z-2*z**2+4*z**3-10*z**4
assert minimum(b*b-(1+4*z))>4
assert minimum(-5*(1+10*z+z*z-2*z**3+5*z**4)+(1+z)**2)>2
assert (-215)%8==1
print('Resultant, odd residues and dyadic square comparisons verified.')
