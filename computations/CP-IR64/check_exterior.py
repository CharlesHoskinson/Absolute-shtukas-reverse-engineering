"""Exact support and finite-minor checks for IR64 on split rational ideals."""
from functools import lru_cache
from itertools import combinations, product
from math import factorial, gcd, prod
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR63"))
from check_minimum import divisors, phi, q_power, ram
from check_rational import determinant


def prime_powers(m):
    for p in divisors(m):
        if len(divisors(p)) == 2:
            q = p
            while m % (q*p) == 0:
                q *= p
            yield p, q


@lru_cache(maxsize=None)
def block(m):
    """Primitive lattice g D_m in power bases. Columns use product of xi_p."""
    pairs = list(prime_powers(m))
    powers = list(product(*(range(phi(q)) for p, q in pairs)))
    gram = [[prod(ram(q, x-y) for (_, q), x, y in zip(pairs, a, b))
             for b in powers] for a in powers]
    cols = []
    for a in powers:
        entries = []
        for (p, q), j in zip(pairs, a):
            entries.append([x-y for x, y in zip(q_power(q, j+q//p), q_power(q, j))])
        cols.append([prod(y[x] for x, y in zip(t, entries)) for t in powers])
    weight = prod(q//p for p, q in pairs)
    rows = []
    for tup in product(*[[(a, b, c) for a in range(q//p)
                          for b, c in combinations(range(p), 2)] for p, q in pairs]):
        row = []
        for powerset in powers:
            row.append(prod(int(x == a+b*(q//p))-int(x == a+c*(q//p))
                            for x, (p, q), (a, b, c) in zip(powerset, pairs, tup)))
        rows.append(row)
    assert gram == [[weight*sum(x[i]*x[j] for x in rows) for j in range(len(cols))]
                    for i in range(len(cols))]
    return cols, gram, rows, weight


def rank(rows, k):
    for r in range(min(k, len(rows)), 0, -1):
        for rr in combinations(rows, r):
            for cc in combinations(range(k), r):
                if determinant_safe([[row[c] for c in cc] for row in rr]):
                    return r
    return 0


def determinant_safe(mat):
    if len(mat) == 1:
        return mat[0][0]
    if len(mat) == 2:
        return mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0]
    assert len(mat) == 3
    return sum((-1)**i * mat[0][i] *
               determinant_safe([row[:i]+row[i+1:] for row in mat[1:]])
               for i in range(3))


def check(n, k, trial, rng):
    # Coordinates in the dual's integral primitive basis, omitting 1/g.
    x = [[int(i == b) for b in range(k)] for i in range(n)]
    if trial:
        for i in range(k, n):
            x[i] = [rng.randrange(-1, 2) for _ in range(k)]
        rng.shuffle(x)
    for row in x:
        for j in range(k):
            row[j] *= (j+1)*(trial+1)
    g = 0
    for tup in combinations(x, k):
        g = gcd(g, determinant_safe(tup))
    assert g == (trial+1)**k*factorial(k)

    tests = []
    gram = [[0]*k for _ in range(k)]
    maps = {}
    i = 0
    for m in divisors(n):
        col, b, rows, weight = block(m)
        part = x[i:i+phi(m)]
        maps[m] = part
        i += phi(m)
        a = [[sum(s*t for s, t in zip(u, v)) for v in zip(*part)]
             for u in zip(*col)]
        for row in rows:
            vals = [sum(s*t for s, t in zip(row, v)) for v in zip(*a)]
            tests.append((vals, weight))
        for t in range(k):
            for u in range(k):
                gram[t][u] += sum(a[r][t]*val*a[c][u]
                                  for r, line in enumerate(b)
                                  for c, val in enumerate(line))

    h = [n]*k
    for selected in product((False, True), repeat=len(maps)):
        forbidden = [row for bit, part in zip(selected, maps.values())
                     if not bit for row in part]
        s = sum(len(part) for bit, part in zip(selected, maps.values()) if bit)
        for t in range(1, k-rank(forbidden, k)+1):
            h[t-1] = min(h[t-1], max(t, s))

    mass = bases = nonzero = 0
    for samples in combinations(tests, k):
        y = determinant_safe([v for v, w in samples])
        if not y:
            continue
        assert y % g == 0
        nonzero += 1
        w = prod(w for v, w in samples)
        bases += w
        mass += w*(y//g)**2
    assert mass*g*g == determinant(gram)
    assert mass >= bases and factorial(k)*bases >= prod(h)
    return nonzero


if __name__ == "__main__":
    rng = Random(20261212)
    planes = nz = 0
    for n in range(1, 13):
        for k in range(1, min(n, 3)+1):
            for trial in range(4):
                nz += check(n, k, trial, rng)
                planes += 1
    print("planes", planes, "nonzero minors", nz)
