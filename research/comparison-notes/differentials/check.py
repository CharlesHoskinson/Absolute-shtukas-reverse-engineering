"""Exact coefficient checks, low degree first. Uses only the standard library."""
from fractions import Fraction
from math import gcd


def mul(f, g):
    h = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            h[i + j] += x * y
    return h


def euler(f):
    return [i * x for i, x in enumerate(f)]


def check(a, b, k):
    c = a + b
    A, B = [1] * a, [1] * b
    # Numerator of q dlog(A / (q^a B)) / dq
    N = [x - y - a * z for x, y, z in
         zip(mul(euler(A), B), mul(A, euler(B)), mul(A, B))]
    assert N[0] == -a and N[-1] == -b
    assert mul(N, [1, -2, 1]) == [-a] + [0]*(b-1) + [c] + [0]*(a-1) + [-b]
    assert 2 * sum(N) == -a*b*c
    # Substitute q^k at the level of Laurent exponents.
    X = [i*k for i in range(a)]
    Y = [i*k for i in range(a, c)]
    assert X + Y == [i*k for i in range(c)]
    jet = Fraction(sum(X), a) - Fraction(sum(Y), b)
    assert 2 * jet == -k*c
    return sum(N), jet


for a in range(1, 31):
    for b in range(1, 31):
        if gcd(a, b) == 1:
            for k in (-1, 0, 1, 2, 5):
                check(a, b, k)
for a, b in [(1, 8), (3, 125)]:
    print(a, b, [check(a, b, k) for k in (1, 2, 0)])
