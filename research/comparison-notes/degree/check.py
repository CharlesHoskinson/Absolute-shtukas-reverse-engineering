"""Exact checks of the first jets and the two lattice indices."""
from fractions import Fraction
from math import gcd, prod


def check(a, b, primes):
    c = a + b
    n = a*b*c
    assert gcd(a, b) == 1
    remainder = n
    for p in primes:
        assert p >= 2 and all(p % k for k in range(2, p))
        assert remainder % p == 0
        while remainder % p == 0:
            remainder //= p
    assert remainder == 1
    radical = prod(set(primes))
    step = n // radical
    # q^i = 1+i*t, t^2=0
    h = c*sum(range(a)) - a*sum(range(c))
    assert 2*h == -n
    assert abs(h)//step == radical//2 and h % step == 0
    assert Fraction(step, a*b) == Fraction(c, radical)
    u = pow(c, -1, a) * step % a if a > 1 else 0
    v = (c*u-step)//a
    assert c*u-a*v == step
    for k in range(-100, 101):
        assert (Fraction(k*radical,n).denominator == 1) == (k % step == 0)
    print(a,b,c,radical,step,h,abs(h)//step,Fraction(c,radical),u,v)


check(1,8,[2,3])
check(3,125,[2,3,5])
