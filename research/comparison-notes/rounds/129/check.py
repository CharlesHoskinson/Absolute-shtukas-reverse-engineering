"""Compare the first-order formulas against exact polynomial matrices."""
from itertools import product
from sympy import Matrix, eye, zeros, symbols, expand

x,y,z=symbols("x y z")
def move(i,a):
    A=eye(4)
    A[i,i+1]=a
    return A

def parts(A):
    t=Matrix(4,4,lambda i,j: expand(z**(j-i)*A[i,j].subs({x:x/z,y:y/z})))
    assert all(f.is_polynomial(z) for f in t)
    a=t.subs(z,0)
    b=t.diff(z).subs(z,0)
    return a,(b*a.inv()).applyfunc(expand),(a.inv()*b).applyfunc(expand)

g=move(1,x+1)*move(0,2*y-1)*move(2,1+x)*move(1,y)
g0,gZ,gY=parts(g)
assert gY!=gZ
F=eye(4)
acc=zeros(4)
for i,a in [(0,1+x),(1,3+y),(2,x-y),(0,2*x-5),(1,1-y),(2,x+3)]:
    f0,_,_=parts(F)
    v=f0*(move(i,1)-eye(4))*f0.inv()
    acc+=a.subs({x:0,y:0})*v
    for j in (-3,1,2):
        h0,hZ,hY=parts(g*F*move(i,j)*F.inv())
        assert h0==g0 and (hY-gY-j*v).applyfunc(expand)==zeros(4)
        assert (hZ-gZ-j*g0*v*g0.inv()).applyfunc(expand)==zeros(4)
    F=F*move(i,a)
    assert (parts(F)[1]-acc).applyfunc(expand)==zeros(4)
    assert (parts(g*F)[1]-gZ-g0*acc*g0.inv()).applyfunc(expand)==zeros(4)
A,B=move(0,2),move(1,3)
assert A*B!=B*A and parts(g*A*B)==parts(g*B*A)
print('Exact polynomial projection, prefix offsets and noncommuting moves checked')

# Within each fibre the chosen direction can differ. Include repeated entries.
for count in product(range(4),repeat=5):
    for j in range(5):
        loss=sum(max(a-b,0) for a,b in zip(count[j:],count[j+1:]+(0,)))
        assert loss>=count[j]
# Union of two fibres with different escaping destinations.
for a,b in product(range(1,12),repeat=2):
    hits=(a,b)
    losses=((a,0),(0,b))
    assert sum(map(sum,losses))==sum(hits)
    assert sum(map(sum,losses))*2==sum(hits)*len(losses)
# Equality at the 1/4 threshold in UT2, projected onto constant coefficients.
# Starting values 0,1. Destination words identity and one unit translation.
assert sum(i+u not in (0,1) for i,u in product(range(2),repeat=2))==1
# A third zero destination destroys spread and makes the loss smaller.
assert sum(i+u not in (0,1) for i,u in product(range(2),(0,0,1)))==1
print('Line multiplicities, fibre selection and threshold examples checked')
# For any relaxed threshold take m+1 zeros and m ones in the starting law.
# One unit translation can match at most m of the zeros to ones.
from fractions import Fraction
for m in range(1,100):
    loss=Fraction(m+1,2*(2*m+1))
    assert loss>Fraction(1,4) and loss-Fraction(1,4)==Fraction(1,8*m+4)
