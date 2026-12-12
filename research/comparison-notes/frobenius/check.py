"""Exact polynomial checks. Coefficients are in ascending order."""
from math import prod, gcd

def bracket(n):
    return [1] * n

def substitute(f, m):
    out = [0] * ((len(f) - 1) * m + 1)
    out[::m] = f
    return out

def multiply(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i+j] += x * y
    return out

for m in (2, 3, 5, 7, 8, 9, 125, 128):
    for n in (2, 3, 5, 7, 8, 9, 125, 128):
        assert multiply(bracket(m), substitute(bracket(n), m)) == bracket(m*n)
for a, b, c in ((1, 8, 9), (3, 125, 128)):
    assert a+b == c and gcd(a, b) == 1
    radical = prod(p for p in (2, 3, 5) if a*b*c % p == 0)
    valuations = []
    u = a*b*c
    for p in (2, 3, 5):
        v = 0
        while u % p == 0:
            u //= p
            v += 1
            assert sum(substitute(bracket(p), p**(v-1))) == p
        valuations.append(v)
    assert u == 1
    print((a,b,c), valuations, radical, a*b*c//radical, c//gcd(c,radical))
