from math import gcd, prod
from sympy import factorint

def rad(n):
    return prod(factorint(n))

for x, k in [(3,3),(5,5),(9,3),(15,15),(25,5),(27,3)]:
    for y in range(1,x,2):
        if gcd(x,y)>1:
            continue
        D,j=x**4,y**4
        A,B=(D-j)//2,(D+j)//2
        H=A**k+B**k
        C,r=divmod(H,D)
        assert not r and C%rad(D)==0 and gcd(A*B,C)==1
        assert gcd(A,B)==1 and A%8==0 and B%8==1
        assert A*B%(x*x-y*y)==0
        assert (B*C)%(rad(B)*C)==0 and (H-B*C)%(8*rad(A//(A & -A))*C)==0
assert ((5**4-2**4)%2)==1
print('Moving odd offsets meet the grid. Even offset fails integrality.')
