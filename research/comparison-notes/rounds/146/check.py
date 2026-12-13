"""Exact controls for the quadratic exclusion and the rational differential test."""
from math import gcd
from sympy import Rational, symbols, diff, cancel, factor

def odd_rad(n):
    while n % 2 == 0:
        n //= 2
    r = 1
    p = 3
    while p*p <= n:
        if n % p == 0:
            r *= p
            while n % p == 0:
                n //= p
        p += 2
    return r*n

def modulus(n):
    return odd_rad(n) * (1 if n % 2 else 4 if n % 32 else 8)

def grid(a, b, mod):
    l, h, u = a*a, b*b, a*b
    return u % (mod(l)*mod(h)) == 0 and (h-u) % (mod(h)*mod(h-l)) == 0

# Removing the dyadic test really admits square-root candidates.
assert grid(3, 5, odd_rad) and not grid(3, 5, modulus)
for b in range(2, 257):
    for a in range(1, b):
        if gcd(a,b) == 1 and (a*a*b*b*(b*b-a*a)) % 16 == 0:
            assert not grid(a,b,modulus)

x = symbols("x")
def residual(t, p):
    u = cancel(diff(p,x)/diff(t,x))
    y = cancel(2*t*(1-t)*u - t*(1-t) - (p-t)**2)
    return factor(t*(1-t)*diff(y,x)/diff(t,x) - 2*(p-t)*y)

# t=1/2 makes the residual vanish for the constant half lift at this
# algebraic parameter. A pointwise zero cannot be treated as an identity.
r = residual(x, Rational(1,2))
assert r != 0 and r.subs(x, Rational(1,2)) == 0
assert residual((1+x)**3/(2*(1+3*x*x)), (1+x)/2) != 0
print("Quadratic grid exclusion, odd-only control and rational residuals checked.")
