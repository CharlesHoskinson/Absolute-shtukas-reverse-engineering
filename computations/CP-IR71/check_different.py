"""Exact different test for orbit hyperplanes, from scalar ghost matrices."""
from random import Random
from fractions import Fraction
from itertools import product

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR70"))

from check_filtered import eliminate, image_length, q_power, phi


def order(b, p, bound):
    v = 0
    while v < bound and b % p == 0:
        b //= p
        v += 1
    return v


def delta(p, e, u, j, l, direct):
    # Scalar problem over pi^e=p u(pi); all the coefficients used here
    # are rational integers. Unramified Frobenius twists do not change
    # lengths: use a Z_p basis at each layer shifted by its Frobenius.
    m = p**j
    nz = [(b, p*c) for b, c in enumerate(u) if c]
    powers = [(1,)+(0,)*(e-1)]
    for _ in range((e-1)*p**j):
        prev = powers[-1]
        z = [0]+list(prev[:-1])
        for b, c in nz:
            z[b] = (z[b]+c*prev[-1]) % m
        powers.append(tuple(z))

    def lifted(i, b, t):
        return [p**(j-i)*x % m for x in powers[b*p**(i-t)]]

    # Starting at the top, span additive coefficient streams and
    # impose each forbidden cyclotomic remainder. A multiple of
    # Phi_(p^i) retains p times the stream on every lower layer.
    rows = []
    for i in range(j, -1, -1):
        for b in range(e):
            rows.append([x for t in range(i+1) for x in lifted(i, b, t)])
        if not i:
            break
        if not i % l:
            pivots, others = eliminate(rows, [y[-e:] for y in rows], p, j, m)
            rows = others+[[p*x % m for x in y] for y in pivots]
        rows = [y[:-e] for y in rows if any(y[:-e])]
    ans = image_length(rows, p, j)
    if direct:
        # Independent check: no descending constraints. Project the
        # whole scalar ghost order to all layers divisible by l.
        size = e*sum(phi(p, t) for t in range(0, j+1, l))
        raw = []
        for i in range(j+1):
            for b in range(e):
                for q in range(phi(p, i)):
                    row = [0]*size
                    off = 0
                    for t in range(0, i+1, l):
                        for a, sign in q_power(p, t, q):
                            for c, x in enumerate(lifted(i, b, t)):
                                row[off+a*e+c] += sign*x
                        off += e*phi(p, t)
                    raw.append(row)
        check = image_length(raw, p, j)-image_length([x[e:] for x in raw], p, j)
        assert ans == check
    return ans


def main():
    rng = Random(7102)
    cases = direct = hits = misses = 0
    for p, j, e, ls in [(2, 1, 2, (2,)), (2, 2, 4, (2, 3)),
                         (2, 3, 8, (2, 3, 4)), (2, 4, 8, (2,)),
                         (2, 4, 16, (3, 5)), (2, 5, 32, (2, 3, 6)),
                         (3, 2, 9, (2, 3)), (3, 3, 27, (2, 4)),
                         (2, 3, 6, (2, 3)), (3, 2, 5, (2, 3))]:
        for l in ls:
            w = lambda t: t-t//l
            top = j-int(j % l == 0)
            k = w(j)
            candidates = [(1,)+(0,)*(e-1)]
            for b in range(1, e):
                for v in set([0, k-1, max(0, k-1-w(order(b, p, j)))]):
                    candidates.append((1,)+(0,)*(b-1)+(p**v,)+(0,)*(e-b-1))
            for _ in range(6):
                candidates.append((1,)+tuple(rng.randrange(p**k) for b in range(1, e)))
            if e <= 4:
                candidates += [(1,)+t for t in product(range(p**k), repeat=e-1)]
            for idx, u in enumerate(dict.fromkeys(candidates)):
                ok = (not e % p**top and all(
                    order(u[b], p, j)+w(order(b, p, j)) >= k-1 for b in range(1, e)))
                test = e*p**j <= 100 and idx < 12
                observed = delta(p, e, u, j, l, test)
                minimum = sum(Fraction(e, p**a) for a in range(1, j+1) if a % l)
                assert observed >= minimum and (observed == minimum) == ok, (
                    p, j, l, u, minimum, observed, ok)
                if ok:
                    dv = min([order(e, p, j+3)*e+e-1]+[
                        (1+order(b*u[b], p, j+3))*e+b-1 for b in range(1, e)])
                    assert dv >= k*e
                    if u[1] == p**(k-1):
                        assert dv == k*e
                hits += int(ok)
                misses += int(not ok)
                cases += 1
                direct += int(test)
    print(cases, "last-layer tests,", hits, "minimizers,", misses, "strict")
    print(direct, "direct cyclotomic projection checks")


if __name__ == "__main__":
    main()
