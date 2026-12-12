"""Exact enumeration of shortest unmarked q-Witt vectors for explicit fields.

The Gram lattice uses the global Teichmuller-Verschiebung basis.
A rational triangular decomposition enumerates all integral vectors of
squared norm <= d. The comparison list uses the stated classification.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


@lru_cache(maxsize=None)
def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


@lru_cache(maxsize=None)
def phi(n):
    return sum(gcd(i, n) == 1 for i in range(n))


@lru_cache(maxsize=None)
def ram(n, a):
    return n*int(a % n == 0)-sum(ram(i, a) for i in divisors(n)[:-1])


@lru_cache(maxsize=None)
def cyclotomic(n):
    z = [-1] + [0]*(n-1) + [1]
    for r in divisors(n)[:-1]:
        t = cyclotomic(r)
        q = [0]*(len(z)-len(t)+1)
        for k in range(len(q)-1, -1, -1):
            q[k] = z[k+len(t)-1]
            for w, x in enumerate(t):
                z[k+w] -= q[k]*x
        assert not any(z)
        z = q
    assert len(z) == phi(n)+1 and z[-1] == 1
    return tuple(z)


@lru_cache(maxsize=None)
def q_power(n, a):
    a %= n
    z = [0]*n
    z[a] = 1
    t = cyclotomic(n)
    for k in range(a-phi(n), -1, -1):
        v = z[k+phi(n)]
        for w, x in enumerate(t):
            z[k+w] -= v*x
    return tuple(z[:phi(n)])


def enumerate_short(gram, bound):
    """LDL decomposition and exact Euclidean ball enumeration."""
    n = len(gram)
    g = [[Fraction(x) for x in row] for row in gram]
    for i in range(n):
        diag = g[i][i]
        assert diag > 0
        for t in range(i+1, n):
            if g[t][i] == 0:
                continue
            scale = g[t][i]/diag
            for u in range(i+1, t+1):
                g[t][u] -= scale*g[u][i]
        for t in range(i+1, n):
            g[t][i] /= diag

    v = [0]*n

    def visit(i, budget):
        if i < 0:
            if any(v):
                yield tuple(v), bound-budget
            return
        t = sum((g[j][i]*v[j] for j in range(i+1, n) if v[j]), Fraction())
        # |x+t|^2 <= budget/diag.
        a, b = t.numerator, t.denominator
        sq = budget*b*b/g[i][i]
        m = isqrt(sq.numerator//sq.denominator)
        for x in range(-((m+a)//b), (m-a)//b+1):
            v[i] = x
            yield from visit(i-1, budget-g[i][i]*(x+t)**2)

    yield from visit(n-1, Fraction(bound))


def field_data(label):
    if label == 'Q':
        return (0, 1), ((1,),), 2
    if isinstance(label, str):
        m = int(label[1:])
        gram = tuple(tuple(ram(m, a-b) for a in range(phi(m))) for b in range(phi(m)))
        return cyclotomic(m), gram, m if m % 2 == 0 else 2*m
    # Squarefree radicand. The power basis is 1, (1+sqrt(t))/2 for t=1 mod 4.
    t = label
    b = int(t % 4 == 1)
    a = (t-b)//(1+3*b)
    return (-a, -b, 1), ((2, b), (b, b*b+2*a if t > 0 else -2*a)), (6 if t == -3 else 4 if t == -1 else 2)


def check(label, n):
    poly, g0, nroots = field_data(label)
    d = len(g0)
    basis = [tuple(int(i == k) for k in range(d)) for i in range(d)]
    one = basis[0]

    def neg(x):
        return tuple(-a for a in x)

    @lru_cache(maxsize=None)
    def mul(x, y):
        z = [0]*(2*d-1)
        for i, t in enumerate(x):
            for j, u in enumerate(y):
                z[i+j] += t*u
        for i in range(d-2, -1, -1):
            a = z[i+d]
            for j, t in enumerate(poly):
                z[i+j] -= a*t
        return tuple(z[:d])

    @lru_cache(maxsize=None)
    def power(x, a):
        if a == 0:
            return one
        z = power(x, a//2)
        return mul(mul(z, z), x) if a % 2 else mul(z, z)

    @lru_cache(maxsize=None)
    def dot(x, y):
        return sum(x[i]*g0[i][k]*y[k] for i in range(d) for k in range(d))

    # Search for roots of unity and the exceptional dyadic scalars.
    # Root count is verified independently. All dyadic scalars, when any
    # exists, differ by a root of unity.
    roots = set()
    special = set()
    for x, h in enumerate_short(g0, 2*d):
        assert dot(x, x) == h
        if h == d and power(x, nroots) == one:
            roots.add(x)
        if h == 2*d and power(x, 2*nroots) == tuple(2**nroots*t for t in one):
            special.add(x)
    assert len(roots) == nroots
    assert len(special) in (0, nroots)
    third = [x for x in roots if x != one and power(x, 3) == one]
    fourth = [x for x in roots if power(x, 2) == neg(one)]
    if n % 4 == 0:
        dyad = [None] + fourth
    elif n % 2 == 0:
        dyad = [None] + list(special)[:1]
    else:
        dyad = [None]
    triad = [None] + (third if n % 3 == 0 else [])
    div = divisors(n)
    labels = [(m, a, y) for m in div for a in range(phi(m)) for y in basis]

    def gram_entry(l, r):
        m, a, y = l
        k, b, t = r
        return (n//m)*(n//k)*sum(ram(v, a-b)*dot(power(y, m//v), power(t, k//v))
                                  for v in divisors(gcd(m, k)))
    gram = [[gram_entry(l, r) for r in labels] for l in labels]

    def add(block, val, m, a, y):
        for i, c in enumerate(q_power(m, a)):
            for b in range(d):
                block[d*i+b] += val*c*y[b]

    # Reconstruct each primitive component by the actual V ghost formula.
    actual = set()
    for vector, norm in enumerate_short(gram, d*n):
        assert norm == d*n, (label, n, vector, norm)
        entries = []
        for m in div:
            block = [0]*(d*phi(m))
            for val, (k, a, y) in zip(vector, labels):
                if val and k % m == 0:
                    add(block, val*(n//k), m, a, power(y, k//m))
            entries.extend(block)
        actual.add(tuple(entries))

    expected = set()
    for sign, a, u, v, t in product((1, -1), range(n), roots, dyad, triad):
        entries = []
        for m in div:
            block = [0]*(d*phi(m))
            h = n//m
            terms = [(a, power(u, h))]
            if v is not None:
                if n % 4 == 0:
                    terms += [(z+n//4, neg(mul(y, power(v, h)))) for z, y in terms]
                elif m % 2:
                    terms = []
                else:
                    chi = (-1)**((h*h-1)//8)
                    den = 2**((h-1)//2)
                    assert all(x % den == 0 for x in power(v, h))
                    scalar = tuple(chi*x//den for x in power(v, h))
                    terms = [(z, mul(y, scalar)) for z, y in terms]
            if t is not None:
                terms += [(z+n//3, neg(mul(y, power(t, h)))) for z, y in terms]
            for b, y in terms:
                add(block, sign, m, b, y)
            entries.extend(block)
        expected.add(tuple(entries))
    assert actual == expected, (label, n, len(actual), len(expected),
                                next(iter(actual-expected), None),
                                next(iter(expected-actual), None))
    assert 6*len(actual) == n*nroots*(2+int(len(dyad)>1))*(3+2*int(len(triad)>1))
    return len(actual)


def main():
    cases = 0
    count = 0
    for label in ('Q', -1, -2, -3, -7, 2, 3, 5, 13, 'Z8', 'Z12'):
        out = {}
        for n in (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 15, 16, 18, 20, 24):
            if label in ('Z12', 'Z8') and n > 12:
                continue
            total = check(label, n)
            out[n] = total
            cases += 1
            count += total
        print(label, out, flush=True)
    print(cases, 'field-level pairs and', count, 'vectors')


if __name__ == '__main__':
    main()
