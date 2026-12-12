"""Exact finite checks for IR61, independent of the Diophantine inputs."""
from fractions import Fraction
from math import floor
from itertools import product


def supports():
    """Exhaust small systems of repeated local components in (3)."""
    tests = 0

    def types(degree, low=1):
        if not degree:
            yield ()
        for e in range(low, degree + 1):
            for rest in types(degree - e, e):
                yield (e,) + rest

    for r in range(2, 10):
        for es in types(r):
            # A residue degree f is represented by f copies of the component.
            for numerators in product((-1, 0, 1), repeat=len(es)):
                a = min(Fraction(n, e) for n, e in zip(numerators, es))
                mean = Fraction(sum(numerators), r)
                diff = Fraction(sum(e - 1 for e in es), r)
                assert a <= mean
                assert int(a.denominator > 1) <= 4 * diff + 2 * r * (mean - a)
                c = -floor(r * a)
                assert a + Fraction(c, r) >= 0
                assert not c % r or a.denominator > 1
                tests += 1
    return tests


def radicands():
    """Test normalized remainders and reconstruction with arbitrary ideal excess."""
    tests = 0
    for r in range(2, 130):
        steps = (r - 1).bit_length()
        for m in range(-2 * r - 1, 2 * r + 2):
            for excess in (0, 1, 5):
                lam = -(m // r) + excess
                initial = m + r * lam
                assert initial >= 0
                assert not initial or m % r or excess
                u = initial
                partial = 0
                for j in range(steps):
                    extra = (m + j * r + excess) % 4
                    nxt = (u + 1) // 2 + extra
                    b = 2 * nxt - u
                    assert b == (u % 2) + 2 * extra >= 0
                    partial += (1 << j) * b
                    u = nxt
                assert (1 << steps) * u - partial == initial
                tests += 1
    return tests


def affine():
    """Check all affine maps and cyclic-inertia ratios in small dimensions."""
    count = 0
    for p, r in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1)):
        pts = list(product(range(p), repeat=r))
        n = len(pts)
        for mat in product(pts, repeat=r):
            images = [tuple(sum(a * b for a, b in zip(row, x)) % p for row in mat)
                      for x in pts]
            if len(set(images)) < n:
                continue
            for trans in pts:
                g = [pts.index(tuple((a + b) % p for a, b in zip(t, trans)))
                     for t in images]
                if g == list(range(n)):
                    continue
                assert 2 * sum(i != j for i, j in enumerate(g)) >= n
                orbit_count = 0
                unused = set(range(n))
                while unused:
                    orbit_count += 1
                    x = next(iter(unused))
                    while x in unused:
                        unused.remove(x)
                        x = g[x]
                power, order, moved_sum = g[:], 1, 0
                while power != list(range(n)):
                    moved_sum += sum(i != j for i, j in enumerate(power))
                    power = [g[x] for x in power]
                    order += 1
                assert moved_sum == order * (n - orbit_count)
                assert (order - 1) * n <= 2 * order * (n - orbit_count)
                count += 1
    return count


if __name__ == "__main__":
    print("local support systems", supports())
    print("valuation reconstructions", radicands())
    print("nonidentity affine permutations", affine())
