"""Exact checks for the mean-height tower. Python 3.12, standard library."""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR60"))
from check_fourier import mult, power, translate


def exterior():
    rng = Random(6701)
    count = minima = 0
    for t in range(1, 10):
        for v in range(2, 9):
            for _ in range(30):
                # Signed local log tables with column sum 0. No assertion
                # that a particular table comes from a number field.
                rows = [[rng.randrange(-5, 6) for _ in range(t)]
                        for _ in range(v-1)]
                rows.append([-sum(column) for column in zip(*rows)])
                subsets = [list(combinations(range(t), j)) for j in range(t+1)]
                hs = [sum(max(sum(row[i] for i in sub) for sub in subs)
                          for row in rows) for subs in subsets]
                assert hs[0] == hs[-1] == 0
                assert all(2*b >= a+c for a, b, c in zip(hs, hs[1:], hs[2:]))
                pairs = sum(max(0, a-b) for row in rows for a in row for b in row)
                assert pairs == 2*sum(hs)
                assert t*max(hs) <= pairs <= 2*(t-1)*max(hs)
                if v <= 3:
                    # An optimal x can be chosen integral here. All entries
                    # away from the balancing last row lie between -5 and 5.
                    def cost(x):
                        return sum(max(0, a-b) for row, b in zip(rows, x)
                                   for a in row)
                    assert max(hs) == min(
                        cost(x+(-sum(x),)) for x in product(range(-5, 6), repeat=v-1))
                    minima += 1
                count += 1
    print(count, "exterior profiles,", minima, "brute-force optimum comparisons")


def trace():
    rng = Random(6702)
    checks = 0
    for r in range(2, 10):
        # Distinct nonintegral rationals with a common nonmonic equation.
        roots = [Fraction((-1)**i*(2*i+1), 2*i+2) for i in range(r)]
        polys = []
        for i, x in enumerate(roots):
            b = [x.denominator]
            for j, y in enumerate(roots):
                if j != i:
                    b = mult(b, [-y.numerator, y.denominator])
            tau = translate(b, x)[0]
            assert tau != 0
            polys.append((b, tau))
        vs = [rng.randrange(1, 32) for _ in roots]
        for s in range(2, 7):
            H = [0]*(4*s*r+1)
            for i, (b, tau) in enumerate(polys):
                z = tau.denominator**(2*s-1)
                diff = b[:]
                diff[0] -= tau
                term = power(b, s)
                for j in range(s):
                    c = z*vs[i]*(-1)**j*comb(s+j-1, j)*tau**(s-1-j)
                    for k, a in enumerate(term):
                        assert (c*a).denominator == 1
                        H[k] += int(c*a)
                    term = mult(term, diff)
            for i, x in enumerate(roots):
                value = polys[i][1].numerator**(2*s-1)*vs[i]
                assert translate(H, x)[:s] == [value]+[0]*(s-1)
                checks += 1
    print(checks, "nonintegral scaled trace jets")


def support():
    # m is the relative local degree, a ramified component of index e
    # has a valuation in (1/e) Z. Test the one-place inequality underlying (10).
    n = 0
    for es in product(range(1, 5), repeat=3):
        for fs in product(range(1, 3), repeat=3):
            r = sum(e*f for e, f in zip(es, fs))
            for vals in product(range(-2, 3), repeat=3):
                total = sum(v*f for v, f in zip(vals, fs))
                if total % r == 0:
                    continue
                mean = Fraction(total, r)
                diff = sum((e-1)*f for e, f in zip(es, fs))
                cost = sum(e*f*abs(Fraction(v, e)-mean)
                           for v, e, f in zip(vals, es, fs))
                if sum(f for e, f in zip(es, fs) if e == 1)*2 <= r:
                    assert diff*4 >= r
                else:
                    assert cost*2 >= 1
                n += 1
    print(n, "fractional-mean support tests")


if __name__ == "__main__":
    exterior()
    trace()
    support()
