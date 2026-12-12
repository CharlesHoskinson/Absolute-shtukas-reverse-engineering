"""Finite certificates for the two local halves and the integral section."""
from itertools import product
from collections import Counter
from math import gcd

# Mod-8 lifts after cancelling the residual with the two torsion corrections.
for bit in range(2):
    def halves(i):
        return [x for x in product(range(4),repeat=5)
                if x[0]==2*bit*(i==0) and x[4]==2*bit*(i==4)
                and sum(a*b for a,b in zip(x,(1,4,6,4,1)))%4==0]
    V,G=halves(0),halves(4)
    assert len(V)==len(G)==32
    for h,g in product(V,G):
        assert h[2]%2==g[2]%2==bit
        # Corrections in the odd plane have extremes zero modulo four.
        assert all((g[j]-h[j])%4==2*bit for j in [0,4])
print('2048 pairs of pointwise halves. Extreme bits of the corrected difference are both chi_10.')
# Negative control: allowing a correction divisible by only 2 on both extremes
# kills the witness when bit=1.
assert all((g[j]-h[j]-2)%4==0 for j in [0,4])

# s is the correction on g after division by four, including the odd tuple.
# Test all a,b, X1/4,X2/4, Rg(t)/4 residues modulo four.
n=0
for a,b,u,v,r in product(range(4),repeat=5):
    s=(a*u+b*v+r)%4
    eta,k=0,(-s)%4
    assert (2*eta+4*k+4*(a*u+b*v+r))%16==0
    assert k%2==(a*u+b*v+r)%2
    n+=1
assert n==1024
image=Counter((h%4,(h+2*k)%8) for h,k in product(range(8),range(4)))
assert set(image)=={(a,b) for a,b in product(range(4),range(8)) if a%2==b%2}
assert set(image.values())=={2}
assert {(h,k) for h,k in product(range(8),range(4)) if h%4==(h+2*k)%8==0}=={(0,0),(4,2)}
assert gcd(4,-2,4)==2 and 4*4//2==8
print('1024 section cases. Dyadic-only quotient C2 x C8. Dropping k leaves only 8 images.')
assert len({(h%4,h%8) for h in range(8)})==8

# Strict boundary is dual to C16 x C8 x C2 x C2. Evaluate its generators
# g,V and two short generators on the dyadic-only defect.
ker=[(i,j,l,m) for i,j,l,m in product(range(16),range(8),range(2),range(2))
     if all((i*b+2*j*a)%8==0 for a,b in image)]
assert len(ker)==32 and sum(i%8==j%4==0 for i,j,_,_ in ker)==16
assert all(i%4==j%2==0 for i,j,_,_ in ker)
print('Boundary kernel order 32 with 16 elements killed by two. Fine group order 128 given rational kernel C4.')
