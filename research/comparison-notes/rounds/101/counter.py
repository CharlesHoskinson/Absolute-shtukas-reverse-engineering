from math import gcd
from fractions import Fraction
x=10
U=x*(x+2)**3
V=(2*x+1)**3
H=(x+2)*(2*x+1)*(x+1)
assert U-V==(x-1)**3*(x+1)
assert gcd(U,V)==27 and Fraction(U,V)==Fraction(640,343)
assert Fraction(H,27*2310)==Fraction(2,45)
assert (30*Fraction(H,27*2310)).denominator!=1
for e in range(1,50):
 for t in range(1,50):
    assert e+min(e,t)>=min(2*e,2*t)
print('Transfer counterexample and dyadic control replayed')
