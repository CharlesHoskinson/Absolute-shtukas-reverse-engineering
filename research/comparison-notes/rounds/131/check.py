"""Rank checks over Q by clearing a common denominator in the conic example."""
from sympy import Matrix, Poly, symbols
from math import isqrt
T=symbols('T')
for v in (3,5,7):
    d=4*v
    m=Poly(T**d-2,T)
    assert ((Poly(1+T**2,T)*Poly(sum((-T**2)**i for i in range(2*v)),T)).rem(m)).as_expr()==-1
    cols=[Poly((1-T**2)**i*(2*T)**j*(1+T**2)**(2*v-i-j),T).rem(m)
          for j in range(v+1) for i in range(v+1)]
    A=Matrix([[p.nth(i) for p in cols] for i in range(d)])
    assert A.rank()==d==(v+1)**2-(v-1)**2
    assert A[:,2]+A[:,2*(v+1)]==A[:,0]
    if v==5:
        assert isqrt(d-1)+1==v and A[:,:d].rank()<d
    print("v, spanning rank, first digit rank",v,d,A[:,:d].rank())
# The strict test can certify formal equality well below full field dimension.
for u in range(2,10):
    v=16*u
    d=(v-1)**u+1
    for h in range(1,5):
        assert (v+1)**u-(v+1-h)**u <= u*h*(v+1)**(u-1)<d
print("Strict threshold and separate-degree bound checked")
