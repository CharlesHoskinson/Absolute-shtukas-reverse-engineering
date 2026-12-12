"""Exact congruence checks for the two q-Witt slope filtrations, Python 3.12.

Import the elementary group-ring functions from CP-IR55. Test local products of
integer rings Z_p[pi], pi^e=p(1+u*pi), with independently marked factors.
"""
from functools import lru_cache
from random import Random
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR55"))
from check_qwitt import phi, q_power


def image_length(rows, p, j):
    """log_p(size of image) of a matrix modulo p^j, via pivot valuations."""
    mod = p**j
    rows = [[x % mod for x in row] for row in rows]
    out = 0
    for a in range(j):
        scale = p**a
        pivots = {}
        deeper = []
        for row in rows:
            for i, t in pivots.items():
                if row[i]:
                    q = row[i] // scale
                    row = [(x-q*y) % mod for x, y in zip(row, t)]
            i = next((i for i, x in enumerate(row) if x % (p*scale)), None)
            if i is not None:
                z = pow(row[i]//scale, -1, mod)
                pivots[i] = [x*z % mod for x in row]
            elif any(row):
                deeper.append(row)
        rows = []
        for row in deeper:
            for i, t in pivots.items():
                if row[i]:
                    q = row[i] // scale
                    row = [(x-q*y) % mod for x, y in zip(row, t)]
            if any(row):
                rows.append(row)
        out += (j-a)*len(pivots)
    return out


def random_flag(d, rng):
    """Unimodular matrix, inverse, and rank of initial segment."""
    a = [[int(i == t) for t in range(d)] for i in range(d)]
    inv = [row[:] for row in a]
    if d > 1:
        for _ in range(d+1):
            i, t = rng.sample(range(d), 2)
            v = rng.choice((-2, -1, 1, 2))
            a[i] = [x+v*y for x, y in zip(a[i], a[t])]
            for row in inv:
                row[t] -= v*row[i]
    return a, inv, rng.randrange(d+1)


def check(p, j, factors, rng):
    # factors = tuples (e, u, mark); each residue degree is one.
    d = sum(e for e, u, mark in factors)
    c = sum(e-1+int(mark > 0) for e, u, mark in factors)
    split = all((p-1)*mark >= e for e, u, mark in factors)
    mod = p**j
    n = d*mod
    coords = [(v, b) for v, (e, u, mark) in enumerate(factors)
              for b in range(mark, mark+e)]
    labels = [(r, a, b) for r in range(j+1)
              for a in range(phi(p, r)) for b in range(d)]
    start = [d*(p**(i-1) if i else 0) for i in range(j+1)]

    @lru_cache(maxsize=None)
    def power(v, b):
        e, u, mark = factors[v]
        assert b >= mark
        if b >= mark+e*j:
            return (0,)*d
        if b < mark+e:
            return tuple(int(t == (v, b)) for t in coords)
        x = power(v, b-e)
        if not u:
            return tuple(p*a % mod for a in x)
        y = power(v, b-e+1)
        return tuple(p*(a+u*b0) % mod for a, b0 in zip(x, y))

    # Rows of the ghost inclusion J_j -> product of marked primitive factors.
    g = [[0]*n for _ in range(n)]
    for col, (r, a, h) in enumerate(labels):
        v, b = coords[h]
        for i in range(r+1):
            for qa, sign in q_power(p, i, a):
                for t, x in enumerate(power(v, b*p**(r-i))):
                    g[start[i]+d*qa+t][col] += sign*x*p**(j-r)

    index = d*sum(p**a for a in range(j))
    assert n*j-image_length(g, p, j) == index

    def ramanujan(r, s):
        if s % p**r == 0:
            return phi(p, r)
        return -p**(r-1) if s % p**(r-1) == 0 else 0

    # Pairing with B_D in coordinates dual to the marked field basis,
    # scaled by p^j. The scalar cyclotomic trace is the Ramanujan sum.
    test_dual = [[0]*n for _ in range(n)]
    for row, (r, a, b) in enumerate(labels):
        for t in range(phi(p, r)):
            z = ramanujan(r, a+t)
            if z:
                w = g[start[r]+d*t+b]
                for col in range(n):
                    test_dual[row][col] += z*w[col]
    assert image_length(test_dual, p, j) == index

    @lru_cache(maxsize=None)
    def frob_matrix(s):
        return list(zip(*(power(v, b*p**s) for v, b in coords)))

    count = nontrivial = hidden = 0
    for trial in range(18):
        flags = [random_flag(d, rng) for _ in range(j+1)]
        if trial < j+1:
            flags = [(a, inv, d if r == trial else 0)
                     for r, (a, inv, k) in enumerate(flags)]
        elif trial == j+1:
            flags = [(a, inv, d) for a, inv, k in flags]

        h = t = err = cap = total = 0
        rows_j = []
        rows_d = []
        # Project J to complementary coordinates, test D on selected ones.
        for r, (a, inv, k) in enumerate(flags):
            f = phi(p, r)
            total += f*k
            h += f*k*(j-r)
            cap += f*min(k, c)*(j-r)
            if r:
                t += p**(r-1)*k
            old = 0
            for s in range(1, r+1):
                fr = [[sum(x[i]*a[i][b] for i in range(d))
                       for b in range(k)] for x in frob_matrix(s)]
                killed = k-image_length(fr, p, 1)
                assert old <= killed
                err += p**(r-s)*(killed-old)
                old = killed
            for q in range(f):
                off = start[r]+d*q
                for b in range(k, d):
                    rows_j.append([sum(inv[b][i]*g[off+i][col] for i in range(d))
                                   for col in range(n)])
                for b in range(k):
                    rows_d.append([sum(a[i][b]*test_dual[off+i][col] for i in range(d))
                                   for col in range(n)])
        # p^j times the entire receiving ghost lattice is in J:
        # multiply pure top lifts at level r by p^r and then apply V^(j-r).
        ij = index-(n-total)*j+image_length(rows_j, p, j)
        idual = image_length(rows_d, p, j)
        assert ij >= h and ij >= t-err
        assert idual >= t and idual >= h-cap
        if split:
            assert (ij, idual) == (h, t)
        elif trial == j:
            # The full top projection alone records the nontrivial incidence.
            assert ij > h
        count += 1
        nontrivial += int(ij < t or idual < h)
        hidden += int(ij > max(h, t-err) or idual > max(t, h-cap))
    return count, nontrivial, hidden


def main():
    rng = Random(20261212)
    total = nontrivial = hidden = blocks = 0
    for p in (2, 3, 5, 7):
        for j in range(1, 5):
            for e in range(1, min(9, 48//p**j)+1):
                for u in ([0] if e == 1 else [0, 1]):
                    for mark in sorted({0, 1, 2, 4, (e+p-2)//(p-1)}):
                        factors = ((e, u, mark),)
                        cases = [factors]
                        if (e+2)*p**j <= 48:
                            cases.append(factors+((1, 0, 0), (1, 0, 1)))
                        for case in cases:
                            a, b, t = check(p, j, case, rng)
                            blocks += 1
                            total += a
                            nontrivial += b
                            hidden += t
    print(blocks, 'local marked products and levels')
    print(total, 'pairs of dual and ideal index comparisons')
    print(nontrivial, 'cases requiring a correction to at least one reverse index')
    print(hidden, 'cases with at least one strict combined bound')


if __name__ == '__main__':
    main()
