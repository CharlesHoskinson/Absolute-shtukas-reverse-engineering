from itertools import product
from fractions import Fraction
for i,j in product(range(3),repeat=2):
    Q=5**i*7**j
    def residue(k):
        return ((2+33*28*k)%5**i,(2+33*20*k)%7**j)
    assert len({residue(k) for k in range(Q)})==Q
    assert all(residue(k)==residue(k+Q) for k in range(Q))
    for f in (0,Fraction(7,3),Fraction(Q,2),-Q-1):
        a=(f//Q)*Q
        x,y=abs(a-f),abs(a+Q-f)
        assert 2*min(x,y)<=Q<=2*max(x,y)
        if 2*f==Q: assert x==y
    if Q>1: assert len({residue(35*k) for k in range(Q)})<Q
print('CRT, midpoint equality and nonunit slope control verified.')
