"""IR30 with a moving numerator. Check the actual grid and a forbidden prime."""
from math import gcd
from sympy import factorint

def divisor(x):
    f = factorint(x)
    v = f.pop(2, 0)
    assert v == 0 or v >= 4
    d = 1 if not v else 4 if v == 4 else 8
    for p in f:
        d *= p
    return d

def accepts(D, j):
    assert gcd(D,j) == 1 and (D-j)%32 == 16 and 0 < j < D
    A,B = (D-j)//2,(D+j)//2
    C = A*A-A*B+B*B
    L,R,H,u = B**3,A**3,D*C,B*C
    assert L+R == H and gcd(L,R) == 1 and L-u == A*B*j
    return u%(divisor(L)*divisor(H)) == (H-u)%(divisor(R)*divisor(H)) == 0

for n in range(6,17):
    D = 3**n
    for j in range((D-16)%32,min(D,500),32):
        if j%3:
            assert accepts(D,j)
            if j%5:
                assert not accepts(D*5**8,j)
print('Cubic grid verified with moving numerators. Denominators with an extra factor of five rejected.')
