"""Supply the pinned CP-IR01, CP-IR02, CP-IR03 and CP-IR16 directories."""

from itertools import product
from fractions import Fraction
from functools import cache
import sys

assert len(sys.argv) == 5
sys.path[:0] = sys.argv[1:]
import check_artin as ir
import check_projected as cp
from tame import TameField, power, multiply

e = ir.ell
ph = e.quadratic_phases()
n = e.witness_normal_forms()
S8 = cp.marked_steinberg(ph)


@cache
def matrix(gs, p):
    rows = []
    weights = []
    for h, g in enumerate(gs):
        for j, row in enumerate(ir.difference_rows(g)):
            # Ordinary strictness uses 32. Prescribe the residual error via 64.
            s = 1 if j >= 2 and (h == 0 or p not in (3, 5, 43)) else 2
            rows.append(tuple(s * x % 64 for x in row))
            weights.append(s)
    return rows, weights, ir.diagonalize([list(r) for r in rows], 64)


def choose(gs, beta, p):
    rows, weights, (L, D, R) = matrix(gs, p)
    target = []
    for h, b in enumerate(beta):
        for j, x in enumerate(b):
            res = (
                (p == 2 and h == 3 and j == 3)
                or (p == 3 and h == 0 and j == 3)
                or (p == 17 and h == 0 and j in (2, 4))
            )
            target.append(weights[len(target)] * (2 * x - 32 * res))
    y = [e.dot(row, target) % 64 for row in L]
    assert all(x % d == 0 for x, d in zip(y, D))
    coeff = [x // d for x, d in zip(y, D)]
    V = tuple(e.dot(row, coeff) % 64 for row in R)
    assert all((e.dot(row, V) - x) % 64 == 0 for row, x in zip(rows, target))
    if p in (2, 3):
        assert tuple(x % 2 for x in V) == (0, 0, 0, 1, 0)
    return V


def witnesses(p):
    frames = set()
    for scale, o in product((1, 3), range(1, 32, 2)):
        gs = ir.marked_generators(p, scale)
        for l, m, t in product(range(16), range(8), range(2)):
            if p == 17 and l % 2 == 0:
                continue  # r reduces to -1
            ks = ir.apply_offsets(gs, ir.base_phases(p), o, (t, l, m, 0, 0, 0), ph)
            if ks is None:
                continue
            beta, _, _ = ir.local_witness(gs, ks, n)
            choose(gs, beta, p)
            frames.add(scale)
            if p == 17:
                I = tuple(x % 16 for x in gs[1])
                ell, M, j = ph[I]
                assert (ell, j) == (0, 0) and (M - o) % 8 == 0
                assert S8[I] == 3 * scale % 4
                assert (2 * M * M - M + S8[I] - 2) % 4 == 2
                assert (1 + M * (M + 1) // 2) % 2 == scale // 2
    assert frames == {1, 3}


words = {
    5: [(-41, -62)],
    43: [(-1, 260)],
    7: [(-9, 33), (10, 168)],
    17: [(11, 354), (-10, -154)],
}
for p in (2, 3, 5, 7, 17, 43):
    witnesses(p)
for p in words:
    field = TameField(p)
    r, s, _ = field.marked_leads(1)
    roots = (r, field.negate(r)) if p in (7, 17) else (r,)
    args = [field.argument(q)[1] for q in roots]
    ramification = 2 if p in (5, 43) else 1
    assert [field.artin(x) for x in args] == [(v, ramification*l) for v,l in words[p]]
    if p == 17:
        standard = power(multiply(*args), Fraction(1, 2))
        actual = multiply(s, power(field.rational(5), -20))
        assert field.equal(actual, field.negate(standard))
print(
    "Local strict vectors and IR3 words checked. The product of the two square roots at 17 requires a sign change."
)


# Evaluate the unreduced two-cocycle on the tame relation. The input l is
# the signed inertia exponent of the IR3 word. delta is a root displacement.
def raw(p, o, n, l, delta, qf, qi, U, wi):
    assert ((p - 1) * qi - 32 * U) % 64 == 0
    kf = o * (n * ((p - 1) // 2) - l) + (p - 1) * delta
    ki = o * n
    # P vanishes on inertia and P(f) paired with theta(f) vanishes.
    fi = -qf * p * ki + 32 * wi
    ipf = -p * qi * kf
    chain = sum(-j * qi * ki for j in range(p))
    return (fi - ipf - chain) * pow(p * o, -1, 64) % 64


for p in (5, 43, 7, 17):
    for s in (1, 3):
        for o in range(1, 64, 2):
            for i, (v, l) in enumerate(words[p]):
                U = int(p == 17)
                for qi, delta in product(range(64), range(2)):
                    if ((p - 1) * qi - 32 * U) % 64:
                        continue
                    for wi in range(U + 1):
                        for qf in (0, 1, 32):
                            value = raw(p, o, v, l, delta, qf, qi, U, wi)
                            assert (
                                value + v * qf + l * qi - 32 * (wi + U * (v + delta))
                            ) % 64 == 0
        if p == 17:
            for delta, wi in product(range(2), repeat=2):
                a = raw(p, s, 11, 354, delta, 0, 2, 1, wi)
                b = raw(p, s, -10, -154, 1 - delta, 0, 2, 1, wi ^ (s // 2))
                assert (a + b + 2 * (354 - 154)) % 64 == 32 * (s // 2)
                bad = raw(p, s, -10, -154, delta, 0, 2, 1, wi ^ (s // 2))
                assert (bad - b) % 64 == 32
print(
    "Tame relation agrees with the corrected word sum. The wrong product sign flips its high bit."
)
