"""Jet cutoff in IR79a §4, with slot-zero sharpness checks."""
from fractions import Fraction
from math import comb

for m in range(1,8):
    for s in range(2,9):
        d = m*s
        t = (d+2)//2
        assert 4*t >= 2*d+2 > 2*t
        for p in (2,3,5,17):
            P = p**(s-1)
            for A in (120,1200):
                w = Fraction(t,A)
                D = A*P
                assert 2*w*D < (2*d+2)*P <= 2*w*(2*D)
                assert (2+4*w)*D >= (2*A+2*d+1)*P

for p in (2,3,5,7,11):
    K = 4*p
    n = K+1
    coeff = sum(comb(n,i)*(-1)**i for i in range(K+1))
    assert (coeff+(-1)**n) == 0
    assert coeff%p != 0 and n <= 6*p
print("Verified cutoff gap, doubling and sharp slot-zero truncation.")
