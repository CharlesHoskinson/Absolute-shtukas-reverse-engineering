"""Exact polynomial identities and a sharp line example for Excursions.md."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from itertools import product
from random import Random

R, X, Y = ring("X,Y", QQ)
rng = Random(132)

def entry(i, j, a):
    return {(i, j): R(a)} if a else {}

def mul(*factors):
    g = {}
    for h in factors:
        z = g.copy()
        for (i, j), b in h.items():
            z[i, j] = z.get((i, j), 0) + b
            for (k, l), a in g.items():
                if l == i:
                    z[k, j] = z.get((k, j), 0) + a*b
        g = {ij: a for ij, a in z.items() if a}
    return g

def split(g, s):
    n, k = {}, {}
    for w in range(1, s+1):
        for i in range(s+1-w):
            j = i+w
            a = g.get((i, j), R.zero)
            for l in range(i+1, j):
                a -= n.get((i, l), 0)*k.get((l, j), 0)
            b = R.from_dict({m: c for m, c in a.items() if sum(m) < w})
            n.update(entry(i, j, b))
            k.update(entry(i, j, a-b))
    assert mul(n, k) == g
    return n, k

def word(seq, s):
    g, inv, deleted, shifts = {}, {}, {}, []
    for i, a in seq:
        c = a.get((0, 0), 0)
        if c:
            shifts.append(mul(g, entry(i, i+1, c), inv))
        deleted = mul(deleted, entry(i, i+1, a-c))
        g = mul(g, entry(i, i+1, a))
        inv = mul(entry(i, i+1, -a), inv)
    assert not mul(g, inv)
    assert not split(deleted, s)[0]
    assert mul(*reversed(shifts), deleted) == g
    assert split(mul(*reversed(shifts)), s)[0] == split(g, s)[0]
    return g, mul(*shifts, deleted)

a, wrong = word([(0, R.one), (1, R.one)], 2)
assert a != wrong
k, x = entry(0, 1, X), entry(1, 2, 1)
assert split(k, 2)[0] == {}
assert split(mul(k, x), 2)[0] == mul(x, entry(0, 2, X)) != x
for s in range(2, 5):
    def sample():
        return word([(rng.randrange(s), X**rng.randrange(1, 8)+Y**2+rng.randrange(-1, 2))
                     for _ in range(3*s)], s)[0]
    for _ in range(10):
        g, h = sample(), sample()
        n, k = split(h, s)
        assert split(mul(g, n), s)[0] == split(mul(g, h), s)[0]
        assert split(mul(g, k), s)[0] == split(g, s)[0]

# A suffix test t*u on two simple directions vanishes along either axis
# at the origin. Deleting one direction at a time detects the mixed term.
def test(t, u):
    return split(mul(entry(0, 1, t), entry(1, 2, u)), 2)[0].get((0, 2), 0)
assert all(test(t, 0) == test(0, t) == 0 for t in range(5))
assert test(1, 1) == 1
for s in range(1, 5):
    P = R.one
    for i in range(s):
        P *= X-i
    for counts in product(range(3), repeat=s+2):
        missed = sum(max(0, a-b) for a, b in zip(counts, counts[1:]+(0,)))
        hits = sum(a for i, a in enumerate(counts) if P.evaluate(X, i) == 0)
        assert hits <= s*missed
        if counts == (1,)*(s+2):
            assert hits == s*missed
print("Verified deletion order, quotient action, reverse obstruction, mixed term and sharp chain bound.")
